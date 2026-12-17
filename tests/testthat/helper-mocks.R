# Hand-made stand-ins for fitted models, shared by the test files.

# Records settings on a hand-made fit as `mostm()` records them on a real one
# (`markov_settings()` with every field fixed by the fit). The prediction
# functions take the patient ID, time and previous-state columns, the order
# and the states from the fit, so a hand-made fit that tests other columns, a
# second-order recursion or particular state labels records them here, and
# so does one with absorbing states (`absorb`) or a gap column (`gap_var`).
# `y_levels` defaults to the states the object itself records.
with_fit_settings <- function(
  model,
  id_var = if (inherits(model, "mostm")) {
    mostr:::markov_model_id_var(model)
  } else {
    attr(model, "markov_id_var", exact = TRUE)
  },
  time_var = "time",
  p_var = "yprev",
  p2_var = NULL,
  y_levels = if (inherits(model, "mostm")) {
    mostr:::markov_model_ylevels_or_null(model)
  } else if (is.list(model) && !is.null(model$yunique)) {
    model$yunique
  } else if (is.list(model) && !is.null(model$ylevels)) {
    model$ylevels
  } else {
    NULL
  },
  absorb = NULL,
  gap_var = NULL,
  fit_data = NULL
) {
  settings <- mostr:::markov_settings(
    id_var = id_var,
    time_var = time_var,
    p_var = p_var,
    p2_var = p2_var,
    y_levels = y_levels,
    absorb = absorb,
    gap_var = gap_var,
    from_fit = setdiff(
      mostr:::markov_settings_fit_fields(),
      if (is.null(y_levels)) "y_levels"
    )
  )
  if (inherits(model, "mostm")) {
    model$settings <- settings
    if (!is.null(fit_data)) {
      model$data$fit <- fit_data
    }
    return(model)
  }
  engine <- if (inherits(model, "borm")) {
    "borm"
  } else if (inherits(model, c("vglm", "robcov_vglm"))) {
    "vglm"
  } else {
    "orm"
  }
  stored_fit <- if (!is.null(fit_data)) {
    fit_data
  } else {
    attr(model, "markov_data", exact = TRUE)
  }
  mostr:::new_mostm(
    fit = model,
    engine = engine,
    settings = settings,
    call = quote(mostm()),
    vcov = list(robust = NULL, model = NULL, info = NULL),
    data = list(
      fit = stored_fit,
      refit = attr(model, "markov_refit_data", exact = TRUE),
      starting_profiles = attr(model, "markov_starting_profile_data", exact = TRUE),
      starting_profile_metadata = attr(model, "markov_starting_profile_metadata", exact = TRUE),
      refit_args = NULL,
      prior_weight_column = NULL
    )
  )
}

# A borm fit as `mostm(engine = "borm")` makes it. Sampling from Stan is too slow
# for the default run, so the posterior draws are real numbers given here, and
# tests mock only the design matrix (see `fake_borm_design()`).
# test-borm.R and test-slow-borm.R cover the design matrix with real fits.
#
# `draws`: one row per posterior draw. The intercepts come first, named
#   "y>=2", "y>=3", ..., which also fixes the number of states, followed by main
#   slopes and (when `qyde > 0`) Y-dependent slopes in column-major order
#   (all `qyde` columns for basis 1, then basis 2, ...).
# `qyde`: number of columns in the Y-dependent effect design matrix Z (0 for PO).
# `ytrans`: function of the state labels (`yunique`) returning a vector or
#   matrix of cut-point basis columns, or a deparsed character vector of one.
# `cluster`: FALSE for a fit without random effects for participants "a" and "b".
# `gamma_draws`: random-effect draws, so that no Stan fit is needed to read
#   them.
# `class`: the class of the underlying fit; c("borm", "rms") as for rmsb fits.
# `family`: link family string ("logistic" by default).
# `p2_var`: the column with the state two visits back for a second-order fit,
#   recorded as `mostm(p2_var = )` records it.
# `absorb`: the absorbing states, recorded as `mostm(absorb = )` records them.
fake_borm <- function(
  draws,
  qyde = 0L,
  ytrans = NULL,
  cluster = TRUE,
  gamma_draws = NULL,
  class = c("borm", "rms"),
  family = "logistic",
  p2_var = NULL,
  absorb = NULL,
  fit_data = NULL
) {
  non_slopes <- sum(startsWith(colnames(draws), "y>="))
  fit <- list(
    draws = draws,
    non.slopes = non_slopes,
    qyde = as.integer(qyde),
    ytrans = ytrans,
    family = family,
    yunique = seq_len(non_slopes + 1L),
    yname = "y",
    clusterInfo = if (cluster) list(name = "id", cluster = c("a", "b")),
    gamma_draws = gamma_draws
  )
  fit <- structure(
    Filter(Negate(is.null), fit),
    class = class
  )
  with_fit_settings(
    fit,
    id_var = "id",
    p2_var = p2_var,
    absorb = absorb,
    fit_data = fit_data
  )
}

# A stand-in for `borm_design_matrix()`: the main design matrix (`second = FALSE`)
# holds `columns` of `newdata` as numbers (factor levels are read as numbers),
# and the Y-dependent design matrix (`second = TRUE`) holds `yde_columns`.
fake_borm_design <- function(columns, yde_columns = character()) {
  as_number <- function(x) {
    if (is.factor(x) || is.character(x)) as.numeric(as.character(x)) else x
  }
  build <- function(newdata, cols) {
    if (length(cols) == 0L) {
      return(matrix(numeric(0), nrow = nrow(newdata), ncol = 0L))
    }
    out <- do.call(cbind, lapply(cols, function(name) as_number(newdata[[name]])))
    colnames(out) <- cols
    out
  }
  function(model, newdata, second = FALSE) {
    if (second) {
      return(build(newdata, yde_columns))
    }
    build(newdata, columns)
  }
}
