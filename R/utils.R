# General package utilities.

# Helper for list access
`%||%` <- function(a, b) if (!is.null(a)) a else b

validate_conf_level <- function(conf_level, arg = "conf_level") {
  if (
    !is.numeric(conf_level) ||
      length(conf_level) != 1L ||
      is.na(conf_level) ||
      !is.finite(conf_level) ||
      conf_level <= 0 ||
      conf_level >= 1
  ) {
    mostr_abort("`", arg, "` must be a single finite number between 0 and 1.")
  }

  conf_level
}

has_nested_columns <- function(data) {
  any(vapply(data, function(x) is.list(x) || !is.null(dim(x)), logical(1)))
}

# Bind data frames row-wise while filling columns missing from individual inputs.
# This scoped helper is not a drop-in replacement for dplyr::bind_rows().
bind_rows_fill <- function(x) {
  x <- Filter(Negate(is.null), x)

  if (length(x) == 0) {
    return(data.frame())
  }

  x <- lapply(x, as.data.frame, stringsAsFactors = FALSE, optional = TRUE)
  # Keep matrix-valued predictors intact and preserve base list-column filling.
  if (any(vapply(x, has_nested_columns, logical(1)))) {
    all_cols <- unique(unlist(lapply(x, names), use.names = FALSE))
    x <- lapply(x, function(df) {
      for (col in setdiff(all_cols, names(df))) {
        df[[col]] <- rep(NA, nrow(df))
      }
      df[, all_cols, drop = FALSE]
    })
    out <- do.call(rbind, x)
    rownames(out) <- NULL
    return(out)
  }
  as.data.frame(data.table::rbindlist(x, use.names = TRUE, fill = TRUE))
}

# Left join while preserving left-hand order and repeated-key expansion.
# This scoped helper is not a drop-in replacement for dplyr::left_join().
left_join_preserve_order <- function(x, y, by) {
  if (
    length(by) == 0L ||
      has_nested_columns(x) ||
      has_nested_columns(y) ||
      any(setdiff(names(y), by) %in% names(x))
  ) {
    left <- as.data.frame(x)[, by, drop = FALSE]
    right <- as.data.frame(y)[, by, drop = FALSE]
    key_names <- if (length(by)) paste0("key", seq_along(by)) else character()
    names(left) <- names(right) <- key_names
    left$.left <- seq_len(nrow(x))
    right$.right <- seq_len(nrow(y))
    rows <- if (length(by)) {
      merge(left, right, by = key_names, all.x = TRUE, sort = FALSE)
    } else {
      expand.grid(
        .right = if (nrow(y)) seq_len(nrow(y)) else NA_integer_,
        .left = seq_len(nrow(x))
      )
    }
    rows <- rows[order(rows$.left, rows$.right), , drop = FALSE]
    out <- cbind(
      x[rows$.left, , drop = FALSE],
      y[rows$.right, setdiff(names(y), by), drop = FALSE]
    )
    rownames(out) <- NULL
    return(out)
  }
  out <- merge(
    data.table::as.data.table(x),
    data.table::as.data.table(y),
    by = by,
    all.x = TRUE,
    sort = FALSE,
    allow.cartesian = TRUE
  )
  data.table::setcolorder(out, c(names(x), setdiff(names(y), by)))
  as.data.frame(out)
}

named_list_to_wide <- function(x, id = seq_along(x), id_name = "boot_id") {
  value_names <- unique(unlist(lapply(x, names), use.names = FALSE))
  out <- data.frame(id, check.names = FALSE)
  names(out) <- id_name

  for (name in value_names) {
    out[[name]] <- vapply(
      x,
      function(item) {
        if (is.null(item) || !name %in% names(item)) {
          return(NA_real_)
        }
        as.numeric(item[[name]][1])
      },
      numeric(1)
    )
  }

  out
}

reorder_columns <- function(data, first) {
  first <- intersect(first, names(data))
  data[, c(first, setdiff(names(data), first)), drop = FALSE]
}

terms_has_offset <- function(terms) {
  offset_terms <- attr(terms, "offset")
  !is.null(offset_terms) && length(offset_terms) > 0
}

stop_unsupported_offset <- function() {
  mostr_abort(
    "Model offsets are not supported by mostr Markov SOP workflows. ",
    "Please remove offset() terms or the offset argument before fitting the model."
  )
}

# Uses names() because `$` would partial-match other fields of the fit.
orm_has_random_effects <- function(model) {
  any(c("sigma", "sigma1", "sigma2", "gamma") %in% names(model))
}

stop_unsupported_orm_random_effects <- function() {
  mostr_abort(
    "Orm fits with random effects are not supported. State occupancy ",
    "probabilities would describe only a patient whose random effect is 0, ",
    "which is not the average over patients, and the patient-clustered ",
    "standard errors would not account for the random effects. Refit without ",
    "`cluster()` and `mix_re()` terms, or use `mostm(engine = \"blrm\")` with ",
    "`cluster(id)` for a random intercept for each patient."
  )
}

with_sop_fallback_notification_scope <- function(code) {
  # This function makes sure that the user only sees the fallback from C++ to R
  # once, even when the SOP calculations are run many times as part of draws.
  old <- getOption("mostr.sop_fallback_notification")
  if (is.environment(old)) {
    return(force(code))
  }
  state <- new.env(parent = emptyenv())
  state$shown <- FALSE
  options(mostr.sop_fallback_notification = state)
  on.exit(options(mostr.sop_fallback_notification = old), add = TRUE)
  force(code)
}

notify_sop_r_engine_fallback <- function(reason = NULL) {
  state <- getOption("mostr.sop_fallback_notification")
  if (is.environment(state) && isTRUE(state$shown)) {
    return(invisible(FALSE))
  }
  if (is.environment(state)) {
    state$shown <- TRUE
  }

  detail <- if (is.null(reason) || !nzchar(reason)) {
    ""
  } else {
    paste0(" Reason: ", reason)
  }
  message(
    "Compiled C++ SOP calculations were not used; ",
    "falling back to the R implementation.",
    detail
  )
  invisible(TRUE)
}

# The row numbers a fit dropped for missing values, from its `na.action`
# record. `Hmisc::na.delete()`, the default of `rms::orm()`, records a list of
# class "delete" whose first element counts the missing values per variable;
# read as row numbers, those counts would drop the wrong rows. A vglm fit stores
# its record inside a list, so each element is read on its own.
na_action_omitted_rows <- function(na_action) {
  if (is.null(na_action)) {
    return(integer())
  }
  omitted <- function(record) {
    if (inherits(record, "delete")) {
      record <- record$omit
    }
    as.integer(record)
  }
  rows <- if (is.list(na_action) && !inherits(na_action, "delete")) {
    unlist(lapply(na_action, omitted), use.names = FALSE)
  } else {
    omitted(na_action)
  }
  rows[!is.na(rows)]
}
