# Random-effects formula parser and prior specification API for
# `engine = "bmostr"` (`class = "bmostr_fit"`).

# =============================================================================
# Random-Effects Formula Parser (`bmostr_parse_re()`)
# =============================================================================

# Unwrap enclosing parentheses around an expression.
bmostr_unwrap_parens <- function(expr) {
  while (is.call(expr) && identical(expr[[1L]], as.name("("))) {
    expr <- expr[[2L]]
  }
  expr
}

# Split an additive AST expression (`a + b + c`) into top-level additive terms.
# Does not split inside parentheses or function calls.
bmostr_split_additive <- function(expr) {
  if (is.call(expr) && identical(expr[[1L]], as.name("+")) && length(expr) == 3L) {
    return(c(bmostr_split_additive(expr[[2L]]), bmostr_split_additive(expr[[3L]])))
  }
  list(expr)
}

# Split a grouping expression `g1 / g2 / g3` into cumulative nested groups
# `list(c("g1"), c("g1", "g2"), c("g1", "g2", "g3"))`, or `g1:g2` into
# `list(c("g1", "g2"))`.
bmostr_parse_re_group <- function(grp_expr, raw_label) {
  grp_expr <- bmostr_unwrap_parens(grp_expr)

  split_slash <- function(e) {
    e <- bmostr_unwrap_parens(e)
    if (is.call(e) && identical(e[[1L]], as.name("/")) && length(e) == 3L) {
      return(c(split_slash(e[[2L]]), split_slash(e[[3L]])))
    }
    list(e)
  }

  split_colon <- function(e) {
    e <- bmostr_unwrap_parens(e)
    if (is.call(e) && identical(e[[1L]], as.name(":")) && length(e) == 3L) {
      return(c(split_colon(e[[2L]]), split_colon(e[[3L]])))
    }
    if (!is.name(e)) {
      mostr_abort(
        "Invalid grouping expression in random-effect term `",
        raw_label,
        "`. Use variable names such as `(1 | center)`, `(1 | center / id)`, ",
        "or `(1 | g1:g2)`."
      )
    }
    as.character(e)
  }

  parts <- split_slash(grp_expr)
  if (length(parts) == 1L) {
    vars <- split_colon(parts[[1L]])
    return(list(list(
      group_vars = vars,
      group_label = paste(vars, collapse = ":")
    )))
  }

  # Nested syntax `g1 / g2 / ...` expands to `g1`, `g1:g2`, ...
  out <- list()
  acc <- character(0)
  for (p in parts) {
    acc <- c(acc, split_colon(p))
    out[[length(out) + 1L]] <- list(
      group_vars = acc,
      group_label = paste(acc, collapse = ":")
    )
  }
  out
}

# Parse the LHS of a random-effect bar term (e.g. `1`, `0 + tx`, `1 + tx`).
bmostr_parse_re_lhs <- function(lhs_expr, op_str, grp_expr, raw_label) {
  lhs_expr <- bmostr_unwrap_parens(lhs_expr)
  if (length(formula_rhs_calls(stats::as.formula(call("~", lhs_expr)), "s")) > 0L) {
    mostr_abort(
      "Smooth terms `s()` are not supported inside random-effect terms (`",
      raw_label,
      "`). Use `s()` in the fixed-effects part of `formula` instead."
    )
  }

  # Reject subtraction other than `-1 + ...` or `... - 1`.
  has_intercept <- TRUE
  slope_exprs <- list()

  walk_lhs <- function(e) {
    e <- bmostr_unwrap_parens(e)
    if (is.call(e) && identical(e[[1L]], as.name("+")) && length(e) == 3L) {
      walk_lhs(e[[2L]])
      walk_lhs(e[[3L]])
      return(invisible(NULL))
    }
    if (is.call(e) && identical(e[[1L]], as.name("-"))) {
      if (length(e) == 2L && is.numeric(e[[2L]]) && e[[2L]] == 1) {
        has_intercept <<- FALSE
        return(invisible(NULL))
      }
      if (length(e) == 3L && is.numeric(e[[3L]]) && e[[3L]] == 1) {
        has_intercept <<- FALSE
        walk_lhs(e[[2L]])
        return(invisible(NULL))
      }
      mostr_abort(
        "Unsupported subtraction in random-effect term `",
        raw_label,
        "`. Use `(0 + x | g)` or `(1 + x || g)`."
      )
    }
    if (is.numeric(e) && length(e) == 1L) {
      if (e == 0) {
        has_intercept <<- FALSE
        return(invisible(NULL))
      }
      if (e == 1) {
        has_intercept <<- TRUE
        return(invisible(NULL))
      }
      mostr_abort(
        "Unsupported numeric constant `",
        e,
        "` in random-effect term `",
        raw_label,
        "`."
      )
    }
    slope_exprs[[length(slope_exprs) + 1L]] <<- e
  }

  walk_lhs(lhs_expr)

  n_terms <- (if (has_intercept) 1L else 0L) + length(slope_exprs)
  if (n_terms == 0L) {
    mostr_abort(
      "Random-effect term `",
      raw_label,
      "` specifies neither an intercept nor a slope."
    )
  }

  # Refuse correlated random slopes (`|` with >1 component, e.g. `(1 + x | g)`
  # or `(0 + x1 + x2 | g)`). Single-component `(1 | g)` and `(0 + x | g)` have
  # no correlation parameter and are always accepted.
  if (identical(op_str, "|") && n_terms > 1L) {
    suggested <- paste0("(", deparse1(lhs_expr), " || ", deparse1(grp_expr), ")")
    mostr_abort(
      "Correlated random slopes such as `",
      raw_label,
      "` are not supported in `engine = \"bmostr\"` v1. ",
      "Use the double-bar syntax `",
      suggested,
      "` for uncorrelated random intercepts and slopes, or `(0 + x | g)` ",
      "for a random slope alone."
    )
  }

  list(has_intercept = has_intercept, slope_exprs = slope_exprs)
}

# Detect whether a formula has any top-level random-effect bar terms `( ... | g )`
# or `( ... || g )`.
bmostr_formula_has_re_bars <- function(formula) {
  if (!inherits(formula, "formula")) {
    return(FALSE)
  }
  rhs <- formula[[length(formula)]]
  terms_ast <- bmostr_split_additive(rhs)
  any(vapply(
    terms_ast,
    function(tm) {
      inner <- bmostr_unwrap_parens(tm)
      is.call(inner) &&
        length(inner) == 3L &&
        is.name(inner[[1L]]) &&
        as.character(inner[[1L]]) %in% c("|", "||")
    },
    logical(1)
  ))
}

# Extract random-effect terms from `formula` and return a clean fixed-effects
# formula (ready for `mostr_build_nonpo_design()`) plus normalized RE term specs.
bmostr_parse_re <- function(formula) {
  if (!inherits(formula, "formula") || length(formula) < 2L) {
    mostr_abort("`formula` must be a valid model formula.")
  }
  has_lhs <- length(formula) == 3L
  lhs_resp <- if (has_lhs) formula[[2L]] else NULL
  rhs <- formula[[length(formula)]]
  rhs_terms <- bmostr_split_additive(rhs)

  fixed_ast <- list()
  re_terms <- list()

  for (tm in rhs_terms) {
    inner <- bmostr_unwrap_parens(tm)
    is_bar <- is.call(inner) &&
      length(inner) == 3L &&
      is.name(inner[[1L]]) &&
      as.character(inner[[1L]]) %in% c("|", "||")

    if (!is_bar) {
      fixed_ast[[length(fixed_ast) + 1L]] <- tm
      next
    }

    op_str <- as.character(inner[[1L]])
    raw_label <- deparse1(tm)
    lhs_parsed <- bmostr_parse_re_lhs(inner[[2L]], op_str, inner[[3L]], raw_label)
    grp_list <- bmostr_parse_re_group(inner[[3L]], raw_label)

    for (grp in grp_list) {
      if (isTRUE(lhs_parsed$has_intercept)) {
        re_terms[[length(re_terms) + 1L]] <- list(
          group_label = grp$group_label,
          group_vars = grp$group_vars,
          is_intercept = TRUE,
          coef_name = "(Intercept)",
          slope_expr = NULL,
          label = paste0(grp$group_label, ":(Intercept)"),
          raw = raw_label
        )
      }
      for (se in lhs_parsed$slope_exprs) {
        se_label <- deparse1(se)
        re_terms[[length(re_terms) + 1L]] <- list(
          group_label = grp$group_label,
          group_vars = grp$group_vars,
          is_intercept = FALSE,
          coef_name = se_label,
          slope_expr = se,
          label = paste0(grp$group_label, ":", se_label),
          raw = raw_label
        )
      }
    }
  }

  # Reject duplicate RE terms (e.g., `(1 | center) + (1 | center)`).
  if (length(re_terms) > 1L) {
    re_labels <- vapply(re_terms, function(x) x$label, character(1))
    dups <- unique(re_labels[duplicated(re_labels)])
    if (length(dups) > 0L) {
      mostr_abort(
        "Duplicate random-effect term(s) in `formula`: ",
        paste0("`", dups, "`", collapse = ", "),
        "."
      )
    }
  }

  # Reconstruct clean fixed-effects formula without RE bars.
  fixed_rhs <- if (length(fixed_ast) == 0L) {
    1
  } else {
    Reduce(function(a, b) call("+", a, b), fixed_ast)
  }
  fixed_formula <- if (has_lhs) {
    stats::as.formula(call("~", lhs_resp, fixed_rhs), env = environment(formula))
  } else {
    stats::as.formula(call("~", fixed_rhs), env = environment(formula))
  }

  group_vars <- unique(unlist(lapply(re_terms, function(x) x$group_vars)))
  slope_vars <- unique(unlist(lapply(
    re_terms,
    function(x) if (!is.null(x$slope_expr)) all.vars(x$slope_expr) else character(0)
  )))

  list(
    fixed_formula = fixed_formula,
    terms = re_terms,
    has_re = length(re_terms) > 0L,
    group_vars = group_vars %||% character(0),
    slope_vars = slope_vars %||% character(0)
  )
}

# Construct group level keys (`"g1"` or `"g1:g2"`) for rows of `data`.
# Returns character vector with `NA_character_` whenever any grouping column is
# missing or absent from `data`.
bmostr_re_group_keys <- function(data, group_vars) {
  n <- nrow(data)
  if (!all(group_vars %in% names(data))) {
    return(rep(NA_character_, n))
  }
  if (length(group_vars) == 1L) {
    v <- data[[group_vars[1L]]]
    out <- as.character(v)
    out[is.na(v)] <- NA_character_
    return(out)
  }
  cols <- lapply(group_vars, function(gv) data[[gv]])
  any_na <- Reduce(`|`, lapply(cols, is.na))
  out <- do.call(paste, c(lapply(cols, as.character), list(sep = ":")))
  out[any_na] <- NA_character_
  out
}

# Build complete RE design specification on complete-case `fit_data`.
# Expands multi-level factor random slopes into one uncorrelated slope term per
# treatment-contrast column so every RE term is a clean scalar vector in Stan.
bmostr_build_re_design <- function(
  re_parsed,
  fit_data,
  eval_env,
  warn_small_j = TRUE
) {
  if (!isTRUE(re_parsed$has_re)) {
    return(list(
      has_re = FALSE,
      terms = list(),
      group_vars = character(0),
      slope_vars = character(0)
    ))
  }

  expanded_terms <- list()
  n <- nrow(fit_data)

  for (tm in re_parsed$terms) {
    missing_g <- setdiff(tm$group_vars, names(fit_data))
    if (length(missing_g) > 0L) {
      mostr_abort(
        "Random-effect grouping variable(s) not found in `data`: ",
        paste0("`", missing_g, "`", collapse = ", "),
        "."
      )
    }

    keys <- bmostr_re_group_keys(fit_data, tm$group_vars)
    if (anyNA(keys)) {
      mostr_abort(
        "Random-effect grouping variable `",
        tm$group_label,
        "` contains missing values after NA removal."
      )
    }

    levels_obs <- if (
      length(tm$group_vars) == 1L && is.factor(fit_data[[tm$group_vars[1L]]])
    ) {
      levels(droplevels(fit_data[[tm$group_vars[1L]]]))
    } else {
      sort(unique(keys))
    }
    J <- length(levels_obs)
    if (J < 2L) {
      mostr_abort(
        "Random-effect grouping variable `",
        tm$group_label,
        "` has fewer than 2 observed levels (",
        J,
        "). At least 2 levels are required."
      )
    }
    level_idx <- match(keys, levels_obs)

    if (isTRUE(tm$is_intercept)) {
      expanded_terms[[length(expanded_terms) + 1L]] <- list(
        group_label = tm$group_label,
        group_vars = tm$group_vars,
        is_intercept = TRUE,
        coef_name = "(Intercept)",
        label = paste0(tm$group_label, ":(Intercept)"),
        levels = levels_obs,
        J = as.integer(J),
        level_idx = as.integer(level_idx),
        slope_vec = rep(1.0, n),
        slope_spec = NULL
      )
      next
    }

    # Random slope: evaluate via `model.frame` + `model.matrix` without intercept
    # (dropping intercept from `~ <slope_expr>`) so numeric predictors stay raw
    # and factors get standard treatment contrasts matching `X_loc`.
    slope_fml <- stats::as.formula(call("~", tm$slope_expr), env = eval_env)
    mf_s <- stats::model.frame(
      slope_fml,
      data = fit_data,
      na.action = stats::na.pass,
      drop.unused.levels = TRUE
    )
    Terms_s <- attr(mf_s, "terms")
    xlev_s <- stats::.getXlevels(Terms_s, mf_s)
    mm_s <- stats::model.matrix(Terms_s, mf_s)
    assign_s <- attr(mm_s, "assign")
    contr_s <- attr(mm_s, "contrasts")
    has_int_s <- length(assign_s) >= 1L && assign_s[1L] == 0L
    X_s <- if (has_int_s) mm_s[, -1L, drop = FALSE] else mm_s
    if (ncol(X_s) < 1L) {
      mostr_abort(
        "Random-slope term `",
        tm$raw,
        "` produced zero design columns."
      )
    }
    if (any(!is.finite(X_s))) {
      mostr_abort(
        "Random-slope term `",
        tm$raw,
        "` contains non-finite values."
      )
    }

    # Small-J guardrail (J <= 3 levels for a random slope).
    if (isTRUE(warn_small_j) && J <= 3L) {
      warning(
        "Random slope `",
        tm$label,
        "` has only ",
        J,
        " observed levels in `",
        tm$group_label,
        "`. With J <= 3 groups, a hierarchical random-slope SD can be poorly ",
        "identified; consider coding a direct interaction `",
        tm$coef_name,
        " * ",
        tm$group_label,
        "` with a shrinkage prior on `b` instead.",
        call. = FALSE
      )
    }

    col_nms <- colnames(X_s) %||% rep(tm$coef_name, ncol(X_s))
    for (ci in seq_len(ncol(X_s))) {
      cn <- col_nms[ci]
      expanded_terms[[length(expanded_terms) + 1L]] <- list(
        group_label = tm$group_label,
        group_vars = tm$group_vars,
        is_intercept = FALSE,
        coef_name = cn,
        label = paste0(tm$group_label, ":", cn),
        levels = levels_obs,
        J = as.integer(J),
        level_idx = as.integer(level_idx),
        slope_vec = as.double(X_s[, ci]),
        slope_spec = list(
          terms = Terms_s,
          xlevels = xlev_s,
          contrasts = contr_s,
          col_name = cn,
          expected_cols = col_nms
        )
      )
    }
  }

  list(
    has_re = length(expanded_terms) > 0L,
    terms = expanded_terms,
    group_vars = re_parsed$group_vars,
    slope_vars = re_parsed$slope_vars
  )
}

# Evaluate a random-slope column on `newdata` using its stored `slope_spec`.
bmostr_eval_re_slope <- function(re_term, newdata) {
  if (isTRUE(re_term$is_intercept)) {
    return(rep(1.0, nrow(newdata)))
  }
  ss <- re_term$slope_spec
  nd <- newdata
  if (length(ss$xlevels) > 0L) {
    nd <- factors_with_fitted_levels(nd, ss$xlevels, "mostr")
  }
  mf <- stats::model.frame(
    ss$terms,
    data = nd,
    na.action = stats::na.pass,
    xlev = ss$xlevels
  )
  mm <- stats::model.matrix(
    ss$terms,
    mf,
    contrasts.arg = if (length(ss$contrasts)) ss$contrasts else NULL
  )
  assign_s <- attr(mm, "assign")
  has_int_s <- length(assign_s) >= 1L && assign_s[1L] == 0L
  X_s <- if (has_int_s) mm[, -1L, drop = FALSE] else mm
  if (!ss$col_name %in% colnames(X_s)) {
    mostr_abort(
      "Could not evaluate random-slope column `",
      ss$col_name,
      "` on `newdata`."
    )
  }
  as.double(X_s[, ss$col_name])
}

# =============================================================================
# Prior Specification Parsing, Defaults & Validation
# =============================================================================

bmostr_valid_prior_classes <- function() {
  c(
    "intercept",
    "b_yprev",
    "b",
    "sds",
    "sd_non_po",
    "sd",
    "intercept_start",
    "b_start",
    "sds_start"
  )
}

# Compute default Dirichlet concentration for K outcome states.
bmostr_default_dirichlet_conc <- function(K) {
  1 / (0.8 + 0.35 * max(as.integer(K) - 3L, 0L))
}

# Parse and validate a single prior distribution string for a given prior class.
# Supported distributions:
#   - "normal(m, s)"
#   - "half_normal(0, s)"
#   - "student_t(df, m, s)"
#   - "exponential(rate)"
#   - "dirichlet(c)"
#   - "flat"
bmostr_parse_prior_string <- function(spec, class_name) {
  if (!is.character(spec) || length(spec) != 1L || is.na(spec) || !nzchar(trimws(spec))) {
    mostr_abort(
      "Each prior specification for `",
      class_name,
      "` must be a single non-empty character string."
    )
  }
  txt <- trimws(spec)
  sd_classes <- c("sds", "sd_non_po", "sd", "sds_start")
  intercept_classes <- c("intercept", "intercept_start")

  if (identical(tolower(txt), "flat")) {
    if (class_name %in% c(sd_classes, intercept_classes)) {
      mostr_abort(
        "A \"flat\" prior is not allowed for `",
        class_name,
        "`. Proper priors are required on thresholds and scale/SD parameters ",
        "for well-posed posterior sampling."
      )
    }
    return(list(dist = "flat", args = numeric(0), raw = "flat"))
  }

  m <- regexec("^([a-zA-Z0-9_]+)\\s*\\(([^)]*)\\)$", txt)
  parts <- regmatches(txt, m)[[1L]]
  if (length(parts) != 3L) {
    mostr_abort(
      "Invalid prior string `\"",
      txt,
      "\"` for `",
      class_name,
      "`. Supported forms: `\"normal(m, s)\"`, `\"half_normal(0, s)\"`, ",
      "`\"student_t(df, m, s)\"`, `\"exponential(rate)\"`, `\"dirichlet(c)\"`, ",
      "or `\"flat\"` (for `b` / `b_yprev` / `b_start` only)."
    )
  }
  dist <- tolower(parts[2L])
  arg_strs <- trimws(strsplit(parts[3L], ",", fixed = TRUE)[[1L]])
  args <- suppressWarnings(as.numeric(arg_strs))
  if (length(args) == 0L || any(!is.finite(args))) {
    mostr_abort(
      "Prior `\"",
      txt,
      "\"` for `",
      class_name,
      "` must have finite numeric hyperparameters."
    )
  }

  arity <- c(
    normal = 2L,
    half_normal = 2L,
    student_t = 3L,
    exponential = 1L,
    dirichlet = 1L
  )
  if (!dist %in% names(arity)) {
    mostr_abort(
      "Unsupported prior distribution `",
      dist,
      "` in `\"",
      txt,
      "\"`. Supported distributions: ",
      paste(c(names(arity), "flat"), collapse = ", "),
      "."
    )
  }
  if (length(args) != arity[[dist]]) {
    mostr_abort(
      "Distribution `",
      dist,
      "` requires ",
      arity[[dist]],
      " parameter(s), got ",
      length(args),
      " in `\"",
      txt,
      "\"`."
    )
  }

  # Class-specific domain & positivity checks.
  if (dist == "dirichlet") {
    if (!class_name %in% intercept_classes) {
      mostr_abort(
        "`dirichlet(c)` is only valid for `intercept` or `intercept_start`, not `",
        class_name,
        "`."
      )
    }
    if (args[1L] <= 0) {
      mostr_abort("`dirichlet(c)` requires concentration `c > 0`.")
    }
  } else if (dist == "exponential") {
    if (!class_name %in% sd_classes) {
      mostr_abort(
        "`exponential(rate)` is only valid for positive SD classes ",
        "(`sds`, `sd_non_po`, `sd`, `sds_start`), not `",
        class_name,
        "`."
      )
    }
    if (args[1L] <= 0) {
      mostr_abort("`exponential(rate)` requires `rate > 0`.")
    }
  } else if (dist == "half_normal") {
    if (!class_name %in% sd_classes) {
      mostr_abort(
        "`half_normal(0, s)` is only valid for positive SD classes ",
        "(`sds`, `sd_non_po`, `sd`, `sds_start`), not `",
        class_name,
        "`."
      )
    }
    if (args[1L] != 0 || args[2L] <= 0) {
      mostr_abort(
        "`half_normal(0, s)` requires location `0` and scale `s > 0`."
      )
    }
  } else if (dist == "normal") {
    if (args[2L] <= 0) {
      mostr_abort("`normal(m, s)` requires scale `s > 0`.")
    }
    if (class_name %in% sd_classes && args[1L] != 0) {
      mostr_abort(
        "For positive SD class `",
        class_name,
        "`, `normal(m, s)` must be centered at 0 (or use `half_normal(0, s)`)."
      )
    }
  } else if (dist == "student_t") {
    if (args[1L] <= 0 || args[3L] <= 0) {
      mostr_abort("`student_t(df, m, s)` requires `df > 0` and `s > 0`.")
    }
    if (class_name %in% sd_classes && args[2L] != 0) {
      mostr_abort(
        "For positive SD class `",
        class_name,
        "`, `student_t(df, m, s)` must be centered at 0."
      )
    }
  }

  list(dist = dist, args = as.double(args), raw = txt)
}

# Format a parsed prior specification into a Stan sampling statement for `lhs`.
bmostr_prior_to_stan_stmt <- function(lhs, parsed) {
  if (parsed$dist == "flat") {
    return(NULL)
  }
  fmt <- function(x) formatC(x, digits = 12L, format = "g")
  switch(
    parsed$dist,
    normal = sprintf("%s ~ normal(%s, %s);", lhs, fmt(parsed$args[1L]), fmt(parsed$args[2L])),
    half_normal = sprintf("%s ~ normal(0, %s);", lhs, fmt(parsed$args[2L])),
    student_t = sprintf(
      "%s ~ student_t(%s, %s, %s);",
      lhs,
      fmt(parsed$args[1L]),
      fmt(parsed$args[2L]),
      fmt(parsed$args[3L])
    ),
    exponential = sprintf("%s ~ exponential(%s);", lhs, fmt(parsed$args[1L])),
    mostr_abort("Internal error: unexpected prior distribution `", parsed$dist, "`.")
  )
}

# Partition `X_loc` columns into:
#   - `yprev_cols`: unpenalized main-effect columns belonging to `p_var` / `p2_var`
#   - `other_b_cols`: all other unpenalized fixed-effect columns
#   - `smooth_blocks`: list of penalized smooth blocks from `design$smooth_meta`
bmostr_partition_loc_columns <- function(design, p_var = "yprev", p2_var = NULL) {
  p_loc <- design$p_loc
  loc_names <- design$loc_names %||% character(0)

  # Collect penalized location column indices (1-based into `X_loc`) from
  # `design$smooth_meta` (`part == "formula"`).
  # In `design$smooth_meta`, `idx0` is 0-based into `theta = [alpha_mid, beta...]`,
  # so `idx0` directly equals the 1-based column index into `X_loc`!
  pen_cols <- integer(0)
  smooth_blocks <- list()
  for (sm in design$smooth_meta) {
    if (!identical(sm$part, "formula")) {
      next
    }
    if (!sm$component %in% c("smooth", "smooth_interaction")) {
      next
    }
    cols_1 <- as.integer(sm$idx0)
    pen_cols <- c(pen_cols, cols_1)
    smooth_blocks[[length(smooth_blocks) + 1L]] <- list(
      term_label = sm$term_label,
      component = sm$component,
      cols = cols_1,
      is_interaction = identical(sm$component, "smooth_interaction")
    )
  }

  unpen_cols <- setdiff(seq_len(p_loc), pen_cols)

  # Identify which unpenalized columns belong to main effects of `p_var`/`p2_var`.
  lag_vars <- Filter(function(v) is.character(v) && length(v) == 1L && nzchar(v), list(p_var, p2_var))
  lag_vars <- unlist(lag_vars)

  Terms_loc <- design$loc_spec$terms
  factors_loc <- attr(Terms_loc, "factors")
  col_assign <- design$loc_spec$col_assign
  fac_rows <- if (!is.null(factors_loc)) rownames(factors_loc) else character(0)

  # Map smooth placeholders back to their underlying variable expression.
  smooth_specs <- design$loc_spec$smooth_specs %||% list()

  is_lag_col <- vapply(
    unpen_cols,
    function(j) {
      if (length(lag_vars) == 0L || is.null(factors_loc)) {
        return(FALSE)
      }
      tm <- col_assign[j]
      if (is.na(tm) || tm < 1L || tm > ncol(factors_loc)) {
        return(FALSE)
      }
      active <- which(factors_loc[, tm] > 0L)
      if (length(active) != 1L) {
        # Interactions (e.g. `yprev:tx`) belong in `b`, not `b_yprev`.
        return(FALSE)
      }
      rnm <- fac_rows[active]
      vars_in_term <- if (rnm %in% names(smooth_specs)) {
        all.vars(smooth_specs[[rnm]]$x_expr)
      } else {
        tryCatch(all.vars(str2lang(rnm)), error = function(e) rnm)
      }
      length(vars_in_term) >= 1L && all(vars_in_term %in% lag_vars)
    },
    logical(1)
  )

  yprev_cols <- unpen_cols[is_lag_col]
  other_b_cols <- unpen_cols[!is_lag_col]

  list(
    unpen_cols = unpen_cols,
    yprev_cols = yprev_cols,
    other_b_cols = other_b_cols,
    smooth_blocks = smooth_blocks,
    yprev_names = loc_names[yprev_cols],
    other_b_names = loc_names[other_b_cols]
  )
}

# Partition `start_design$X_loc` columns into unpenalized slopes (`b_start`)
# and penalized smooth blocks (`sds_start`).
bmostr_partition_start_columns <- function(start_design) {
  if (is.null(start_design)) {
    return(list(
      unpen_cols = integer(0),
      unpen_names = character(0),
      smooth_blocks = list()
    ))
  }
  p_loc <- as.integer(start_design$p_loc)
  loc_names <- start_design$loc_names %||% character(0)
  pen_cols <- integer(0)
  smooth_blocks <- list()
  for (sm in start_design$smooth_meta) {
    if (!identical(sm$part, "formula")) {
      next
    }
    if (!sm$component %in% c("smooth", "smooth_interaction")) {
      next
    }
    cols_1 <- as.integer(sm$idx0)
    pen_cols <- c(pen_cols, cols_1)
    smooth_blocks[[length(smooth_blocks) + 1L]] <- list(
      term_label = sm$term_label,
      component = sm$component,
      cols = cols_1,
      is_interaction = identical(sm$component, "smooth_interaction")
    )
  }
  unpen_cols <- setdiff(seq_len(p_loc), pen_cols)
  list(
    unpen_cols = unpen_cols,
    unpen_names = loc_names[unpen_cols],
    smooth_blocks = smooth_blocks
  )
}

# Build the default `mostr_priors` data frame from `design` + `re_spec`
# (+ optional joint starting-state model `start_spec` / `start_design`).
bmostr_build_default_priors <- function(
  design,
  re_spec,
  p_var = "yprev",
  p2_var = NULL,
  start_spec = NULL,
  start_design = NULL
) {
  part <- bmostr_partition_loc_columns(design, p_var = p_var, p2_var = p2_var)
  K <- design$K
  conc <- bmostr_default_dirichlet_conc(K)
  conc_str <- sprintf("dirichlet(%s)", formatC(conc, digits = 4L, format = "g"))

  rows <- list(
    data.frame(
      class = "intercept",
      coef = "(Intercept)",
      prior = conc_str,
      description = sprintf(
        "Centered baseline state probabilities (Dirichlet concentration for K = %d states)",
        K
      ),
      stringsAsFactors = FALSE
    )
  )

  if (length(part$yprev_names) > 0L) {
    rows[[length(rows) + 1L]] <- data.frame(
      class = "b_yprev",
      coef = part$yprev_names,
      prior = "student_t(3, 0, 10)",
      description = "Previous-state transition slope",
      stringsAsFactors = FALSE
    )
  }

  if (length(part$other_b_names) > 0L) {
    rows[[length(rows) + 1L]] <- data.frame(
      class = "b",
      coef = part$other_b_names,
      prior = "normal(0, 5)",
      description = "Fixed-effect slope",
      stringsAsFactors = FALSE
    )
  }

  if (length(part$smooth_blocks) > 0L) {
    s_coefs <- vapply(part$smooth_blocks, function(b) b$term_label, character(1))
    s_is_int <- vapply(part$smooth_blocks, function(b) isTRUE(b$is_interaction), logical(1))
    rows[[length(rows) + 1L]] <- data.frame(
      class = "sds",
      coef = s_coefs,
      prior = ifelse(s_is_int, "exponential(2)", "exponential(1)"),
      description = ifelse(
        s_is_int,
        "Smooth interaction penalty SD",
        "Main smooth penalty SD"
      ),
      stringsAsFactors = FALSE
    )
  }

  if (length(design$npo_term_specs) > 0L) {
    npo_coefs <- vapply(design$npo_term_specs, function(t) t$term_label, character(1))
    rows[[length(rows) + 1L]] <- data.frame(
      class = "sd_non_po",
      coef = npo_coefs,
      prior = "exponential(2)",
      description = "Non-proportional-odds log-spacing SD",
      stringsAsFactors = FALSE
    )
  }

  if (isTRUE(re_spec$has_re)) {
    re_coefs <- vapply(re_spec$terms, function(t) t$label, character(1))
    re_is_int <- vapply(re_spec$terms, function(t) isTRUE(t$is_intercept), logical(1))
    rows[[length(rows) + 1L]] <- data.frame(
      class = "sd",
      coef = re_coefs,
      prior = ifelse(re_is_int, "exponential(1)", "exponential(2)"),
      description = ifelse(
        re_is_int,
        "Random-intercept SD",
        "Random-slope SD"
      ),
      stringsAsFactors = FALSE
    )
  }

  conc_start <- NULL
  if (!is.null(start_spec) && length(start_spec$start_labels) >= 2L) {
    S_start <- length(start_spec$start_labels)
    conc_start <- bmostr_default_dirichlet_conc(S_start)
    conc_start_str <- sprintf("dirichlet(%s)", formatC(conc_start, digits = 4L, format = "g"))
    rows[[length(rows) + 1L]] <- data.frame(
      class = "intercept_start",
      coef = "(Intercept)",
      prior = conc_start_str,
      description = sprintf(
        "Centered baseline starting-state probabilities (Dirichlet concentration for S = %d starting states)",
        S_start
      ),
      stringsAsFactors = FALSE
    )

    if (!is.null(start_design)) {
      spart <- bmostr_partition_start_columns(start_design)
      if (length(spart$unpen_names) > 0L) {
        rows[[length(rows) + 1L]] <- data.frame(
          class = "b_start",
          coef = spart$unpen_names,
          prior = "normal(0, 2.5)",
          description = "Starting-state covariate slope",
          stringsAsFactors = FALSE
        )
      }
      if (length(spart$smooth_blocks) > 0L) {
        ss_coefs <- vapply(spart$smooth_blocks, function(b) b$term_label, character(1))
        ss_is_int <- vapply(spart$smooth_blocks, function(b) isTRUE(b$is_interaction), logical(1))
        rows[[length(rows) + 1L]] <- data.frame(
          class = "sds_start",
          coef = ss_coefs,
          prior = ifelse(ss_is_int, "exponential(2)", "exponential(1)"),
          description = ifelse(
            ss_is_int,
            "Starting-state smooth interaction penalty SD",
            "Starting-state smooth penalty SD"
          ),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  class(out) <- c("mostr_priors", "data.frame")
  attr(out, "dirichlet_conc_exact") <- conc
  if (!is.null(conc_start)) {
    attr(out, "dirichlet_conc_start_exact") <- conc_start
  }
  out
}

# Validate and merge user `prior = list(...)` overrides into the default table.
bmostr_resolve_priors <- function(user_prior, defaults) {
  tbl <- defaults
  tbl$source <- "default"

  if (!is.null(user_prior)) {
    if (!is.list(user_prior) || is.null(names(user_prior)) || any(names(user_prior) == "")) {
      mostr_abort(
        "`prior` must be a named list with entries chosen from: ",
        paste0("`", bmostr_valid_prior_classes(), "`", collapse = ", "),
        "."
      )
    }
    bad_cls <- setdiff(names(user_prior), bmostr_valid_prior_classes())
    if (length(bad_cls) > 0L) {
      mostr_abort(
        "Unknown prior class(es) in `prior`: ",
        paste0("`", bad_cls, "`", collapse = ", "),
        ". Valid classes are: ",
        paste0("`", bmostr_valid_prior_classes(), "`", collapse = ", "),
        "."
      )
    }

    for (cls in names(user_prior)) {
      val <- user_prior[[cls]]
      if (is.null(val)) {
        next
      }
      if (!is.character(val) || length(val) == 0L || anyNA(val)) {
        mostr_abort(
          "`prior$",
          cls,
          "` must be a character string or named character vector."
        )
      }

      cls_rows <- which(tbl$class == cls)
      if (length(cls_rows) == 0L) {
        mostr_abort(
          "Prior supplied for class `",
          cls,
          "`, but this model has no parameters of class `",
          cls,
          "`. Run `default_priors()` to inspect the parameters of your model."
        )
      }

      nms <- names(val)
      if (cls %in% c("intercept", "intercept_start")) {
        if (length(val) != 1L || (!is.null(nms) && any(nzchar(nms) & nms != "(Intercept)"))) {
          mostr_abort(
            "`prior$",
            cls,
            "` must be a single prior string, e.g. ",
            "`prior = list(",
            cls,
            " = \"dirichlet(1)\")`."
          )
        }
        bmostr_parse_prior_string(unname(val[1L]), cls)
        tbl$prior[cls_rows] <- trimws(unname(val[1L]))
        tbl$source[cls_rows] <- "user"
        next
      }

      # Single unnamed string overrides all parameters in `cls`.
      if (is.null(nms) || all(!nzchar(nms))) {
        if (length(val) != 1L) {
          mostr_abort(
            "Unnamed `prior$",
            cls,
            "` must have length 1 (to set a single prior for all `",
            cls,
            "` parameters). To override individual parameters, pass a named ",
            "character vector."
          )
        }
        bmostr_parse_prior_string(val[1L], cls)
        tbl$prior[cls_rows] <- trimws(val[1L])
        tbl$source[cls_rows] <- "user"
        next
      }

      if (any(!nzchar(nms))) {
        mostr_abort(
          "All elements of named `prior$",
          cls,
          "` must be named (use `default = \"...\"` for a class-wide fallback)."
        )
      }
      if (anyDuplicated(nms)) {
        mostr_abort(
          "Duplicate parameter name(s) in `prior$",
          cls,
          "`: ",
          paste0("`", unique(nms[duplicated(nms)]), "`", collapse = ", "),
          "."
        )
      }

      valid_coefs <- tbl$coef[cls_rows]
      specific_nms <- setdiff(nms, "default")
      unknown_nms <- setdiff(specific_nms, valid_coefs)
      if (length(unknown_nms) > 0L) {
        mostr_abort(
          "Unknown parameter name(s) in `prior$",
          cls,
          "`: ",
          paste0("`", unknown_nms, "`", collapse = ", "),
          ". Valid names for `",
          cls,
          "` are: ",
          paste0("`", valid_coefs, "`", collapse = ", "),
          ". Call `default_priors()` to list all overridable names."
        )
      }

      if ("default" %in% nms) {
        bmostr_parse_prior_string(val[["default"]], cls)
        tbl$prior[cls_rows] <- trimws(val[["default"]])
        tbl$source[cls_rows] <- "user"
      }
      for (nm in specific_nms) {
        bmostr_parse_prior_string(val[[nm]], cls)
        hit <- cls_rows[match(nm, valid_coefs)]
        tbl$prior[hit] <- trimws(val[[nm]])
        tbl$source[hit] <- "user"
      }
    }
  }

  # Parse every resolved prior into structured form for Stan code generation.
  parsed_list <- vector("list", nrow(tbl))
  for (i in seq_len(nrow(tbl))) {
    p <- bmostr_parse_prior_string(tbl$prior[i], tbl$class[i])
    # Preserve full double precision for untouched default Dirichlet concentrations.
    if (
      tbl$class[i] == "intercept" &&
        tbl$source[i] == "default" &&
        p$dist == "dirichlet" &&
        !is.null(attr(defaults, "dirichlet_conc_exact"))
    ) {
      p$args <- as.double(attr(defaults, "dirichlet_conc_exact"))
    } else if (
      tbl$class[i] == "intercept_start" &&
        tbl$source[i] == "default" &&
        p$dist == "dirichlet" &&
        !is.null(attr(defaults, "dirichlet_conc_start_exact"))
    ) {
      p$args <- as.double(attr(defaults, "dirichlet_conc_start_exact"))
    }
    parsed_list[[i]] <- p
  }

  class(tbl) <- c("mostr_priors", "data.frame")
  list(table = tbl, parsed = parsed_list)
}

#' Inspect default priors for `engine = "bmostr"`
#'
#' Lists every parameter and default prior distribution that
#' `mostm(..., engine = "bmostr")` will use for a given model specification,
#' together with the exact parameter names that can be overridden through the
#' `prior = list(...)` argument.
#'
#' @param formula A model formula with the ordinal state (or `Ocens(lo, hi)`)
#'   as the response, optionally including penalized smooths `s(...)` and
#'   uncorrelated random effects such as `(1 | center)`, `(1 | center / id)`,
#'   `(1 + tx || group)`, or `(0 + tx | group)`.
#' @param data A data frame containing the variables referenced by `formula`,
#'   `non_po`, and `start_formula`.
#' @param non_po Optional one-sided formula specifying predictors with
#'   non-proportional-odds log-spacing effects (for example `~ tx` or
#'   `~ tx + s(time)`).
#' @param p_var Name of the previous-state column (`"yprev"` by default).
#'   Main-effect columns of `p_var` (and `p2_var`, if supplied) receive the
#'   wider `b_yprev` prior (`"student_t(3, 0, 10)"`) so strong state
#'   persistence is not over-shrunk.
#' @param p2_var Optional name of the second-order previous-state column
#'   (`NULL` by default).
#' @param start_states Optional vector of allowed non-absorbing starting state
#'   labels when modeling unknown starting states jointly in Stan.
#' @param start_formula Optional one-sided formula for the joint Bayesian
#'   starting-state model used with `start_states` (default `~ 1`; supports
#'   baseline covariates and `s()` smooths, such as `~ age + site` or
#'   `~ s(age) + site`).
#'
#' @return A data frame of class `c("mostr_priors", "data.frame")` with columns
#'   `class`, `coef`, `prior`, and `description`.
#'
#' @details
#' Pass overrides to `mostm(..., engine = "bmostr", prior = list(...))` using
#' the `class` names (`"intercept"`, `"b_yprev"`, `"b"`, `"sds"`,
#' `"sd_non_po"`, `"sd"`, and when `start_states` is supplied,
#' `"intercept_start"`, `"b_start"`, `"sds_start"`). Each slot accepts either a
#' single prior string (applied to every parameter in that class) or a named
#' character vector overriding individual `coef` names (with an optional
#' `default = "..."` fallback for remaining parameters in that class).
#'
#' Supported prior distribution strings are `"normal(m, s)"`,
#' `"half_normal(0, s)"`, `"student_t(df, m, s)"`, `"exponential(rate)"`,
#' `"dirichlet(c)"` (for `intercept` and `intercept_start`), and `"flat"` (for
#' `b`, `b_yprev`, and `b_start` only).
#'
#' See [the Bayesian bmostr article](https://scjohannes.github.io/mostr/articles/bayesian-bmostr.html)
#' for general prior customization and prior predictive checks, and
#' [the unobserved states article](https://scjohannes.github.io/mostr/articles/missing-states.html)
#' for `Ocens()` and joint Bayesian `start_states` / `start_formula` priors.
#'
#' @examples
#' trajectories <- sim_markov("actt2", n_patients = 60, times = 1:6, seed = 1)
#' md <- prepare_markov_data(trajectories, absorb = 8)
#' default_priors(ordered(y) ~ yprev + s(time) + tx, data = md, non_po = ~ tx)
#'
#' @seealso [mostm()]
#' @export
default_priors <- function(
  formula,
  data,
  non_po = NULL,
  p_var = "yprev",
  p2_var = NULL,
  start_states = NULL,
  start_formula = ~1
) {
  start_formula_supplied <- !missing(start_formula)
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    mostr_abort("`formula` must be a two-sided model formula.")
  }
  if (missing(data) || !is.data.frame(data)) {
    mostr_abort("`data` must be supplied as a data frame.")
  }
  if (is.null(start_states) && isTRUE(start_formula_supplied)) {
    mostr_abort("`start_formula` can only be used together with `start_states`.")
  }

  eval_env <- parent.frame()
  re_parsed <- bmostr_parse_re(formula)
  fixed_formula <- re_parsed$fixed_formula
  mostm_check_smooth_and_nonpo(fixed_formula, non_po, engine = "bmostr")

  old_contrasts <- options(
    contrasts = c(unordered = "contr.treatment", ordered = "contr.treatment")
  )
  on.exit(options(old_contrasts), add = TRUE)

  ranges <- mostm_state_ranges(fixed_formula, data, engine = "bmostr")
  is_ocens <- isTRUE(ranges$ocens)
  work_data <- data
  work_fixed <- fixed_formula
  if (is_ocens) {
    exact_st <- markov_exact_states(ranges)
    work_data$.markov_state <- factor(
      exact_st,
      levels = ranges$labels,
      ordered = TRUE
    )
    work_fixed[[2L]] <- quote(.markov_state)
  }

  # `k` and `sp` inside `s()` are settings, not columns (see `mostr_data_vars()`).
  all_needed_vars <- unique(c(
    mostr_data_vars(work_fixed),
    if (!is.null(non_po)) mostr_data_vars(non_po) else character(0),
    re_parsed$group_vars,
    re_parsed$slope_vars
  ))
  resp_expr <- work_fixed[[2L]]
  rhs_plain_vars <- setdiff(all_needed_vars, all.vars(resp_expr))
  plain_rhs <- if (length(rhs_plain_vars) > 0L) {
    paste(sprintf("`%s`", rhs_plain_vars), collapse = " + ")
  } else {
    "1"
  }
  plain_fml <- stats::as.formula(
    paste(deparse1(resp_expr), "~", plain_rhs),
    env = environment(formula) %||% eval_env
  )
  mf_plain <- stats::model.frame(
    plain_fml,
    data = work_data,
    na.action = stats::na.omit,
    drop.unused.levels = TRUE
  )
  Y <- stats::model.response(mf_plain, "any")
  if (is.null(Y) || NCOL(Y) > 1L) {
    mostr_abort("`default_priors()` requires a univariate ordinal response.")
  }

  if (length(Y) >= 2L && (is.null(ranges) || length(unique(as.character(Y))) == length(ranges$labels))) {
    nact <- attr(mf_plain, "na.action")
    omitted <- na_action_omitted_rows(nact)
    fit_data <- if (length(omitted) == 0L) {
      work_data
    } else {
      work_data[-omitted, , drop = FALSE]
    }
    rec <- mostr_recode_y(Y)
    K <- length(rec$ylevels)
    kmid <- rec$kmid
  } else {
    # Sparse / intermittent missingness (e.g., n_obs == 0) where no or few
    # rows are simultaneously complete in y and yprev: build design metadata
    # from rows with complete covariates and all observed states in `ranges`.
    if (is.null(ranges) || length(ranges$labels) < 2L) {
      mostr_abort("`default_priors()` requires at least two observed outcome states.")
    }
    K <- length(ranges$labels)
    exact_lo <- ranges$lo[!is.na(ranges$lo) & ranges$lo == ranges$hi]
    if (length(exact_lo) > 0L) {
      freq_ex <- tabulate(exact_lo, nbins = K)
      wm <- which(cumsum(freq_ex) >= 0.5 * length(exact_lo))[1L]
      kmid <- if (K == 2L) 1L else max(as.integer(wm) - 1L, 1L)
    } else {
      kmid <- max(1L, as.integer(ceiling((K - 1L) / 2)))
    }
    cov_vars <- setdiff(rhs_plain_vars, p_var)
    ok_cov <- if (length(cov_vars) > 0L) {
      stats::complete.cases(work_data[, cov_vars, drop = FALSE])
    } else {
      rep(TRUE, nrow(work_data))
    }
    fit_data <- work_data[ok_cov, , drop = FALSE]
    if (nrow(fit_data) < 2L) {
      mostr_abort("`default_priors()` requires at least two rows with complete covariates.")
    }
    if (p_var %in% names(fit_data) && anyNA(fit_data[[p_var]])) {
      non_na_p <- fit_data[[p_var]][!is.na(fit_data[[p_var]])]
      fill_p <- if (length(non_na_p) > 0L) non_na_p[1L] else ranges$labels[1L]
      fit_data[[p_var]][is.na(fit_data[[p_var]])] <- fill_p
    }
    fit_data$.markov_state <- factor(
      rep_len(ranges$labels, nrow(fit_data)),
      levels = ranges$labels,
      ordered = TRUE
    )
    work_fixed[[2L]] <- quote(.markov_state)
  }

  design <- mostr_build_nonpo_design(
    formula = work_fixed,
    non_po = non_po,
    fit_data = fit_data,
    K = K,
    kmid = kmid,
    eval_env = eval_env
  )
  re_spec <- bmostr_build_re_design(
    re_parsed = re_parsed,
    fit_data = fit_data,
    eval_env = eval_env,
    warn_small_j = FALSE
  )

  start_spec_dp <- NULL
  start_design_dp <- NULL
  if (!is.null(start_states)) {
    labels_all <- if (!is.null(ranges)) ranges$labels else as.character(rec$ylevels)
    start_labels <- unique(as_state_labels(start_states))
    if (!length(start_labels) || anyNA(start_labels) || any(!nzchar(start_labels))) {
      mostr_abort(
        "`start_states` must be a non-empty vector of state labels with no ",
        "missing values."
      )
    }
    unknown <- setdiff(start_labels, labels_all)
    if (length(unknown)) {
      mostr_abort(
        "`start_states` names ",
        paste(unknown, collapse = ", "),
        if (length(unknown) == 1L) ", which is not a state" else ", which are not states",
        " of the response (the states are ",
        paste(labels_all, collapse = ", "),
        ")."
      )
    }
    start_pos <- sort(match(start_labels, labels_all))
    start_labels <- labels_all[start_pos]

    if (!inherits(start_formula, "formula") || length(start_formula) != 2L) {
      mostr_abort(
        "`start_formula` must be a one-sided formula, such as `~ 1` or ",
        "`~ age + site`."
      )
    }
    if (terms_has_offset(stats::terms(start_formula, specials = "offset"))) {
      mostr_abort("Offsets are not supported in `start_formula`.")
    }
    mostm_check_random_effects(start_formula, engine = "mostr")
    mostm_check_strata(start_formula, engine = "mostr")
    mostm_check_smooth_and_nonpo(start_formula, non_po = NULL, engine = "mostr")

    st_vars <- all.vars(start_formula)
    missing_st <- setdiff(st_vars, names(data))
    if (length(missing_st)) {
      mostr_abort(
        "Variable",
        if (length(missing_st) > 1L) "s " else " ",
        paste0("`", missing_st, "`", collapse = ", "),
        " in `start_formula` ",
        if (length(missing_st) > 1L) "are" else "is",
        " not in `data`."
      )
    }
    rw_chk <- mostr_rewrite_s_calls(start_formula[[2L]], prefix = ".__mostr_st_")
    terms_chk <- stats::terms(stats::as.formula(call("~", rw_chk$expr)))
    has_cov <- length(attr(terms_chk, "term.labels")) > 0L

    start_spec_dp <- list(
      labels = labels_all,
      start_labels = start_labels,
      start_pos = start_pos,
      formula = start_formula,
      has_covariates = has_cov,
      vars = st_vars
    )

    if (isTRUE(has_cov) && length(start_labels) >= 2L) {
      st_df <- data
      if (length(st_vars) > 0L) {
        st_df <- st_df[stats::complete.cases(st_df[, st_vars, drop = FALSE]), , drop = FALSE]
      }
      if (nrow(st_df) < 2L) {
        mostr_abort(
          "Not enough complete rows in `data` to inspect `start_formula` priors."
        )
      }
      S_st <- length(start_labels)
      st_df$.markov_start_state <- factor(
        rep_len(start_labels, nrow(st_df)),
        levels = start_labels,
        ordered = TRUE
      )
      start_fml <- stats::update(start_formula, .markov_start_state ~ .)
      start_design_dp <- mostr_build_nonpo_design(
        formula = start_fml,
        non_po = NULL,
        fit_data = st_df,
        K = S_st,
        kmid = max(1L, as.integer(ceiling((S_st - 1L) / 2))),
        eval_env = environment(start_formula) %||% eval_env
      )
    }
  }

  bmostr_build_default_priors(
    design = design,
    re_spec = re_spec,
    p_var = p_var,
    p2_var = p2_var,
    start_spec = start_spec_dp,
    start_design = start_design_dp
  )
}

#' @export
print.mostr_priors <- function(x, ...) {
  print.data.frame(x, row.names = FALSE, right = FALSE, ...)
  invisible(x)
}
