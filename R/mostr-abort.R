# Raising errors.
#
# Every error that mostr raises goes through mostr_abort(), never stop(). The
# rule is in AGENTS.md; "Errors" in ARCHITECTURE.md describes the design.

# Raise an error of class `mostr_error`.
#
# `...` are message parts, pasted together without a separator as stop() does,
# so `mostr_abort("`x` must have length ", n, ".")` reads like the stop() call
# it replaced. The message is used literally: braces and `%` are not
# interpolated, and there are no cli bullets.
#
# `class` adds classes in front of `mostr_error`, so callers can catch one kind
# of error. `data` is a named list of extra fields stored in the condition, read
# back with `condition$field`.
#
# `call` is the call shown as "Error in `f()`:". The default,
# mostr_error_call(), is the call of the exported function the user called, so
# users never see the name of an internal function. `NULL` shows no call.
#
# A single error condition, as in `mostr_abort(e)` inside an error handler, is
# re-raised unchanged, gaining class `mostr_error` if it lacks it.
mostr_abort <- function(
  ...,
  class = NULL,
  data = list(),
  call = mostr_error_call()
) {
  if (...length() == 1L && inherits(..1, "error")) {
    condition <- ..1
    if (!inherits(condition, "mostr_error")) {
      base_class <- intersect(class(condition), c("error", "condition"))
      class(condition) <- c(
        setdiff(class(condition), base_class),
        "mostr_error",
        base_class
      )
    }
    rlang::cnd_signal(condition)
  }
  force(call)
  # Fields are spliced into rlang::abort(), so a field named like one of its
  # arguments (`body`, `parent`, ...) would silently change the error instead.
  fields <- names(data) %||% rep("", length(data))
  if (any(fields == "") || any(fields %in% names(formals(rlang::abort)))) {
    rlang::abort(
      "`data` must hold named fields that aren't rlang::abort() arguments.",
      .internal = TRUE
    )
  }
  message <- paste(unlist(lapply(list(...), as.character)), collapse = "")
  rlang::abort(
    message,
    class = c(class, "mostr_error"),
    !!!data,
    call = call,
    use_cli_format = FALSE
  )
}

# The call of the exported mostr function the user called, or NULL.
#
# Walks the call stack for frames that run an exported function. It takes the
# innermost one called from outside the package: that is the call the user
# wrote, even when `sops(fit)` in `inferences(sops(fit))` is evaluated inside
# another exported function. If every such frame was called from package code
# (test files run in an environment inside the namespace, for example), it
# takes the outermost one. With no exported function on the stack, as in a
# parallel worker or a direct call of an internal function, it returns NULL and
# no call is shown.
#
# A call made through do.call() holds the function itself rather than its name,
# which rlang would not show, so the exported name replaces it.
mostr_error_call <- function() {
  namespace <- topenv(environment(mostr_error_call))
  exported <- mget(
    getNamespaceExports(namespace),
    envir = namespace,
    mode = "function",
    ifnotfound = list(NULL),
    inherits = FALSE
  )
  exported <- Filter(Negate(is.null), exported)
  in_namespace <- function(fn) {
    is.function(fn) &&
      !is.primitive(fn) &&
      identical(topenv(environment(fn)), namespace)
  }
  export_index <- function(fn) {
    if (!in_namespace(fn)) {
      return(NA_integer_)
    }
    match(TRUE, vapply(exported, identical, logical(1), fn))
  }

  # The last frame is this function's own.
  n_frames <- sys.nframe() - 1L
  parents <- sys.parents()
  outermost <- NULL
  chosen <- NULL
  for (i in seq_len(n_frames)) {
    index <- export_index(sys.function(i))
    if (is.na(index)) {
      next
    }
    if (is.null(outermost)) {
      outermost <- c(i, index)
    }
    parent <- parents[[i]]
    if (parent == 0L || !in_namespace(sys.function(parent))) {
      chosen <- c(i, index)
    }
  }
  found <- chosen %||% outermost
  if (is.null(found)) {
    return(NULL)
  }
  call <- sys.call(found[[1L]])
  head <- call[[1L]]
  named <- is.symbol(head) ||
    (is.call(head) && identical(head[[1L]], as.name("::")))
  if (!named) {
    call[[1L]] <- as.name(names(exported)[[found[[2L]]]])
  }
  call
}

# Shared and classed error helpers --------------------------------------------

stop_unsupported_offset <- function() {
  mostr_abort(
    "Model offsets are not supported by mostr Markov SOP workflows. ",
    "Please remove offset() terms or the offset argument before fitting the model."
  )
}

stop_unsupported_orm_random_effects <- function() {
  mostr_abort(
    "Orm fits with random effects are not supported. State occupancy ",
    "probabilities would describe only a participant whose random effect is 0, ",
    "which is not the average over participants, and the participant-clustered ",
    "standard errors would not account for the random effects. Refit without ",
    "`cluster()` and `mix_re()` terms, or use `mostm(engine = \"borm\")` with ",
    "`cluster(id)` for a random intercept for each participant."
  )
}

stop_unsupported_ocens <- function() {
  mostr_abort(
    "Censored responses (`Ocens()`) are not supported by mostr Markov SOP ",
    "workflows. State occupancy recursion requires an observed discrete state ",
    "at each visit to carry forward into the previous-state predictor. ",
    "Use an uncensored discrete ordinal response instead."
  )
}

stop_unsupported_borm_mix_re <- function() {
  mostr_abort(
    "`mix_re()` random-effect terms are not supported for `engine = \"borm\"`. ",
    "Only normal random intercepts via bare `cluster(id)` are supported."
  )
}

stop_unsupported_markov_link <- function(link = NULL) {
  message <- paste0(
    "Only cumulative-logit models are supported; ",
    "refit the model with a logit link."
  )
  mostr_abort(
    message,
    class = "mostr_unsupported_link",
    data = list(
      link = if (length(link)) as.character(link) else NA_character_
    )
  )
}

# Every fit made by `mostm()` records its states; an object without them can't
# label the state occupancy probabilities.
stop_no_fitted_states <- function() {
  mostr_abort(
    "The fitted model does not record its states in fitted order. Refit it ",
    "with `mostm()`."
  )
}

# Only `rmsb::borm()` fits have random effects, so `include_re = TRUE` on any
# other fit would otherwise be ignored without notice. Every public function
# with an `include_re` argument calls this before doing any work.
stop_include_re_without_borm <- function(model, include_re) {
  if (!isTRUE(include_re)) {
    return(invisible(NULL))
  }
  if (is_borm_model(model)) {
    return(invisible(NULL))
  }
  fit <- sops_model_fit(model)
  engine <- sops_model_engine(model) %||%
    markov_model_engine(model) %||%
    class(fit)[1]
  mostr_abort(
    "`include_re = TRUE` adds each participant's random effect to the ",
    "predictions, and only models fitted with `rmsb::borm()` ",
    "(`mostm(engine = \"borm\")`) have random effects. This model was fitted ",
    "with engine \"",
    engine,
    "\"; drop `include_re` or set it to FALSE."
  )
}

# Since rms 8.2-0, the "LM" algorithm relaxes its damping slowly (by 1.5 instead
# of 10 after each accepted step), so it often needs more than orm()'s default
# 30 iterations: suggest it only together with a larger `maxit`. Measured Nov
# 2026 on simulated ACTT-2 data: with `maxit = 100` LM converged in every case
# under rms 8.1-1 and 8.2-1, at most 98 iterations. Small data sets where a
# state never follows some previous state have no finite estimates, which is
# why merging rare states is suggested too.
stop_failed_orm_fit <- function() {
  mostr_abort(
    "`rms::orm()` could not fit the model: its fitting algorithm stopped ",
    "without finding the coefficient estimates. You can try another ",
    "algorithm with more iterations, `opt_method = \"LM\", maxit = 100`, ",
    "scale the covariates with `scale = TRUE`, or simplify the model, for ",
    "example by removing covariates that are nearly collinear or by merging ",
    "states that are rarely observed."
  )
}

# Refuse setting the model's time or gap column in `variables`, whether named in
# a list or given as bare names. The recursion overwrites both at every visit
# (`assign_sop_visit()`), so a value set here had no effect: a comparison of two
# times was exactly 0 with standard error 0 (issue #29). `plot_lp_difference()`
# and `plot_transitions()` set the same columns at each visit, where such a
# value plotted a difference of 0 or failed with an obscure error; `plot = TRUE`
# words the message for a plot, which has no `time_map`.
stop_visit_columns_in_variables <- function(variables, settings, plot = FALSE) {
  names_set <- if (is.character(variables)) variables else names(variables)
  visit_columns <- c(settings$time_var, settings$gap_var)
  column <- intersect(names_set, visit_columns)
  if (length(column) == 0L) {
    return(invisible(NULL))
  }
  column <- column[[1L]]
  role <- if (identical(column, settings$time_var)) {
    "the model's time column"
  } else {
    "the time since the previous visit (`gap_var`)"
  }
  if (plot) {
    computed <- "the plot is computed visit by visit"
    advice <- "Choose the visits with `times`."
  } else {
    computed <- "SOPs are computed visit by visit"
    advice <- paste0(
      "Choose the visits with `times`; functions that total time ",
      "also take `time_map`, which gives the elapsed time of each visit."
    )
  }
  mostr_abort(
    "`variables` cannot set `",
    column,
    "`, ",
    role,
    ": ",
    computed,
    ", and this column is set at each ",
    "visit from `times`, so a value given in `variables` would have no ",
    "effect. ",
    advice
  )
}

# Refuse starting profiles whose previous state (or state two visits back in a
# second-order model) is absorbing. `source` identifies where the rows came
# from: "newdata", "stored", or "rows".
stop_absorbing_start <- function(
  data,
  settings,
  source = c("newdata", "stored", "rows")
) {
  source <- match.arg(source)
  absorb <- settings$absorb
  p_var <- settings$p_var
  id_var <- if (identical(source, "stored")) settings$id_var
  if (length(absorb) == 0L || !is.data.frame(data) || nrow(data) == 0L) {
    return(invisible(NULL))
  }
  absorb_labels <- as_state_labels(absorb)
  for (column in c(p_var, settings$p2_var)) {
    if (!column %in% names(data)) {
      next
    }
    values <- as_state_labels(data[[column]])
    hit <- !is.na(values) & values %in% absorb_labels
    if (!any(hit)) {
      next
    }
    states <- unique(values[hit])
    state_text <- if (length(states) == 1L) {
      paste0("the absorbing state ", states)
    } else {
      paste0("one of the absorbing states ", paste(states, collapse = ", "))
    }
    rows_text <- switch(
      source,
      newdata = "starting profiles in `newdata`",
      stored = "starting profiles stored by `mostm()`",
      rows = "prediction rows"
    )
    reason <- if (identical(column, p_var)) {
      paste0(
        "A participant in an absorbing state can't leave it, so state occupancy ",
        "probabilities must start from a non-absorbing state."
      )
    } else {
      paste0(
        "`",
        column,
        "` is the state two visits back, and a participant in an absorbing state ",
        "can't leave it, so such a participant would still be in that state at ",
        "the start. State occupancy probabilities must start from a ",
        "non-absorbing history."
      )
    }
    advice <- switch(
      source,
      newdata = "Remove those participants from `newdata`.",
      stored = paste0(
        "Supply `newdata` without those participants",
        if (!is.null(id_var) && id_var %in% names(data)) {
          paste0(
            " (`",
            id_var,
            "` ",
            markov_format_participant_ids(data[[id_var]][hit]),
            ")"
          )
        },
        "."
      ),
      rows = paste0(
        "Remove those rows from `newdata`, and if `variables` sets `",
        column,
        "`, use non-absorbing states only."
      )
    )
    mostr_abort(
      "`",
      column,
      "` is ",
      state_text,
      " for ",
      sum(hit),
      " of the ",
      nrow(data),
      " ",
      rows_text,
      ". ",
      reason,
      " ",
      advice
    )
  }
  invisible(NULL)
}

# Every column the model uses needs a value in every prediction row. Without
# this check a missing value reached the engines: vglm's
# stats::model.matrix() dropped the row, so with two profiles the other
# profile's probabilities filled both rows and were returned without a word,
# and orm and borm stopped with errors about invalid probabilities that named
# no column.
stop_missing_predictors <- function(
  model,
  data,
  settings,
  set_columns = character(),
  data_arg = "newdata"
) {
  used <- markov_model_variables(model)
  if (is.null(used) || !is.data.frame(data) || nrow(data) == 0L) {
    return(invisible(NULL))
  }
  columns <- setdiff(
    intersect(used, names(data)),
    c(
      settings$time_var,
      settings$gap_var,
      settings$id_var,
      if (is_borm_model(model)) borm_cluster_var(sops_model_fit(model)),
      set_columns
    )
  )
  counts <- vapply(
    columns,
    function(column) {
      missing <- is.na(data[[column]])
      if (!is.null(dim(missing))) {
        missing <- rowSums(missing) > 0
      }
      sum(missing)
    },
    numeric(1)
  )
  counts <- counts[counts > 0]
  if (length(counts) == 0L) {
    return(invisible(NULL))
  }
  mostr_abort(
    "The model's predictors have missing values: ",
    paste0("`", names(counts), "` in ", counts, collapse = ", "),
    " of the ",
    nrow(data),
    " prediction rows. Predictions need a value of every column the model ",
    "uses; fill in those values or remove those rows from `",
    data_arg,
    "`."
  )
}

stop_missing_by_values <- function(profiles, by, variables = NULL) {
  if (is.null(by) || is.null(profiles)) {
    return(invisible(NULL))
  }
  profiles <- add_observed_by_columns(profiles, variables, by)
  for (column in intersect(by, names(profiles))) {
    n_missing <- sum(is.na(profiles[[column]]))
    if (n_missing == 0L) {
      next
    }
    n_profiles <- nrow(profiles)
    mostr_abort(
      "`by` names `",
      observed_by_label(column),
      "`, which is missing for ",
      n_missing,
      " of the ",
      n_profiles,
      " profiles being averaged. A profile with a missing `by` value belongs ",
      "to no group, so it would be left out of every average. Drop or impute ",
      "those participants first, for example by removing them from `newdata` or ",
      "from the data given to `mostm()`."
    )
  }
  invisible(NULL)
}

# `avg_sops()` and `avg_state_time()` return the set value in the column of
# each variable in `variables`, so a `by` group of the observed value would
# need the same column name.
stop_by_names_set_variable <- function(by, variables, fn) {
  clash <- intersect(by, names(variables))
  if (length(clash) == 0L) {
    return(invisible(NULL))
  }
  name <- clash[1L]
  mostr_abort(
    "`by` names `",
    name,
    "`, which `variables` also sets. In the result of `",
    fn,
    "`, the `",
    name,
    "` column holds the value that was set, so it cannot also hold groups of ",
    "the value each participant was observed with. The averages for each set ",
    "value are already returned without `by`. To average within groups of ",
    "the observed value, copy the column first, in `newdata` or in the data ",
    "given to `mostm()`, for example ",
    "`newdata$observed_",
    name,
    " <- newdata$",
    name,
    "`, and use `by = \"observed_",
    name,
    "\"`."
  )
}

# Delta inference refuses second-order models, so for them only MVN draws
# are offered.
stop_starting_state_conditional_only <- function(object) {
  advice <- if (is.null(markov_result_settings(object)$p2_var)) {
    'use `method = "delta", vcov = "conditional"` or `method = "mvn"`.'
  } else {
    'use `method = "mvn"`.'
  }
  mostr_abort(
    "Setting the starting state with `variables` supports only conditional ",
    "variance: ",
    advice
  )
}

stop_individual_conditional_only <- function(object) {
  mostr_abort(
    delta_individual_subject(object),
    ' supports only `vcov = "conditional"` or a coefficient covariance matrix.'
  )
}

crossed_threshold_advice <- function() {
  paste0(
    "Check the covariate values of those profiles, which are often outside ",
    "the range of the data, or simplify the model's non-proportional ",
    "(partial proportional-odds) terms."
  )
}

stop_crossed_thresholds <- function(
  profiles,
  n_profiles,
  time,
  minimum,
  draws = NULL,
  n_draws = NULL,
  draws_lower_bound = FALSE
) {
  where <- paste0(
    profiles,
    " of the ",
    n_profiles,
    if (n_profiles == 1) " profile" else " profiles",
    " at time ",
    as.character(time)
  )
  if (!is.null(draws)) {
    where <- paste0(
      where,
      if (draws_lower_bound) " in at least " else " in ",
      draws,
      " of the ",
      n_draws,
      " posterior draws"
    )
  }
  message <- paste0(
    "The fitted cut-points (thresholds) of the partial proportional-odds ",
    "model cross for ",
    where,
    ", so the model gives a negative probability for a state (as low as ",
    format(minimum, digits = 3),
    "). State occupancy probabilities aren't defined there. ",
    crossed_threshold_advice()
  )
  mostr_abort(
    message,
    class = "mostr_crossed_thresholds",
    data = list(
      profiles = profiles,
      n_profiles = n_profiles,
      time = time,
      minimum_probability = minimum,
      draws = draws,
      n_draws = n_draws,
      draws_lower_bound = if (!is.null(draws)) draws_lower_bound
    )
  )
}

# Stop when any draw of a simulation or bootstrap loop had crossed cut-points.
# `unit` names the draws in the plural, for example "simulation draws".
stop_crossed_threshold_draws <- function(results, unit, unit_one) {
  crossed <- which(vapply(
    results,
    inherits,
    logical(1),
    what = "mostr_crossed_threshold_draw"
  ))
  if (length(crossed) == 0L) {
    return(invisible(results))
  }
  first <- results[[crossed[1L]]]$condition
  message <- paste0(
    "The fitted cut-points (thresholds) of the partial proportional-odds ",
    "model cross in ",
    length(crossed),
    " of the ",
    length(results),
    " ",
    unit,
    ", so those ",
    unit,
    " give a negative probability for a state. State occupancy ",
    "probabilities aren't defined there, so no confidence intervals were ",
    "computed. In the first such ",
    unit_one,
    " (number ",
    crossed[1L],
    "), the cut-points cross for ",
    first$profiles,
    " of the ",
    first$n_profiles,
    if (first$n_profiles == 1) " profile" else " profiles",
    " at time ",
    as.character(first$time),
    ". ",
    crossed_threshold_advice()
  )
  mostr_abort(
    message,
    class = "mostr_crossed_thresholds",
    data = list(
      draws = length(crossed),
      n_draws = length(results),
      first = first
    )
  )
}

# Abort when fewer than 2 non-crossing MVN draws remain after dropping draws
# with intersecting linear predictors.
stop_insufficient_noncrossed_draws <- function(n_crossed, n_total) {
  n_crossed <- as.integer(n_crossed)
  n_total <- as.integer(n_total)
  n_valid <- max(0L, n_total - n_crossed)
  mostr_abort(
    "Model cut-points cross (giving negative state probabilities) in ",
    n_crossed,
    " of ",
    n_total,
    " simulation draws; only ",
    n_valid,
    if (n_valid == 1L) " valid draw remains" else " valid draws remain",
    " (at least 2 are required to form an interval).",
    class = "mostr_crossed_thresholds",
    data = list(
      draws = n_crossed,
      n_draws = n_total,
      n_valid = n_valid
    )
  )
}

stop_sop_delta_too_large <- function(required_bytes, max_bytes, purpose) {
  message <- paste0(
    purpose,
    " requires ",
    format(required_bytes, scientific = FALSE, trim = TRUE),
    " bytes, above the analytical delta-method limit of ",
    format(max_bytes, scientific = FALSE, trim = TRUE),
    " bytes. Increase option `mostr.delta_max_bytes` only if the ",
    "required allocation is acceptable."
  )
  mostr_abort(
    message,
    class = "mostr_delta_too_large",
    data = list(
      required_bytes = as.double(required_bytes),
      max_bytes = as.double(max_bytes),
      purpose = purpose
    )
  )
}

stop_execution_plan_too_large <- function(required_bytes, max_bytes) {
  message <- paste0(
    "Compiled SOP designs require ",
    format(required_bytes, scientific = FALSE),
    " bytes, above the execution-plan limit of ",
    format(max_bytes, scientific = FALSE),
    " bytes."
  )
  mostr_abort(
    message,
    class = "mostr_execution_plan_too_large",
    data = list(
      required_bytes = required_bytes,
      max_bytes = max_bytes
    )
  )
}

stop_plot_times_before_first_followup <- function(labels, first_followup) {
  mostr_abort(
    "`times` includes ",
    format_sop_visit_list(labels),
    ", before the first follow-up visit (",
    first_followup,
    ") of the stored starting profiles. These profiles hold each participant's ",
    "state before that visit, so the plot starts there. Request times from ",
    first_followup,
    " on, or supply `newdata` with each participant's state before the first ",
    "requested time."
  )
}
