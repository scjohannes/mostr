# Package-wide constants, validated options, and scoped internal state.
#
# Constants live in `.mostr_constants` and are read through `mostr_const()`.
# Package options live in `.mostr_options` (with defaults and validators) and
# are read through `mostr_option()`. Scoped internal state lives in
# `.mostr_state` and is read or temporarily overridden through `mostr_state()`
# and `with_mostr_state()`. Unknown keys abort via `mostr_abort(..., call = call)`
# so misspelled keys report the calling internal function.

.mostr_constants <- list(
  # Rounding alone can make a probability negative by a few multiples of 1e-16;
  # values below -crossed_threshold_tolerance indicate crossed cut-points. Must
  # stay equal to `kCrossedTolerance` in `src/sops.cpp`.
  crossed_threshold_tolerance = 1e-10,
  prior_weight_column = ".mostr_prior_weight",
  internal_column_prefix = ".markov_",
  engines = c("orm", "vglm", "borm"),
  matrix_symmetry_tol = 1e-8,
  cor_pd_rel_tol = 1e-10,
  vglm_jacobian_asym_tol = 1e-5,
  replay_abs_tol = 1e-12,
  replay_rel_tol = 1e-10,
  sim_prob_rounding_tol = 1e-12,
  borm_chunk_size_fallback = 10L,
  borm_avg_chunk_size_fallback = 50L,
  # Must stay equal to `kSobolMaxDim` in `src/sobol_jk256.h`.
  sobol_max_dim = 256L,
  # Default draw counts when `n_draws = NULL`: 4096 single-replicate RQMC draws
  # for frequentist MVN, 1000 resamples for bootstrap/FWB (`borm` uses all
  # stored posterior draws when `n_draws = NULL`).
  mvn_default_n_draws = 4096L,
  mvn_psd_neg_rel_tol = 1e-10,
  bootstrap_default_n_draws = 1000L
)

validate_mostr_key <- function(name, valid_names, kind, call) {
  if (
    !is.character(name) ||
      length(name) != 1L ||
      is.na(name) ||
      !nzchar(name)
  ) {
    mostr_abort(
      "Internal ",
      kind,
      " key must be a single non-empty character string.",
      call = call
    )
  }
  if (!name %in% valid_names) {
    mostr_abort(
      "Unknown mostr ",
      kind,
      " key: `",
      name,
      "`.",
      call = call
    )
  }
  name
}

mostr_const <- function(name, call = rlang::caller_env()) {
  name <- validate_mostr_key(name, names(.mostr_constants), "constant", call)
  .mostr_constants[[name]]
}

validate_option_non_negative_number <- function(value, option_name) {
  if (
    length(value) != 1L ||
      !is.numeric(value) ||
      is.na(value) ||
      value < 0
  ) {
    mostr_abort(
      "Option `",
      option_name,
      "` must be a non-negative number."
    )
  }
  as.double(value)
}

validate_option_positive_number <- function(value, option_name) {
  if (
    length(value) != 1L ||
      !is.numeric(value) ||
      is.na(value) ||
      value <= 0
  ) {
    mostr_abort(
      "Option `",
      option_name,
      "` must be a positive number."
    )
  }
  as.double(value)
}

validate_option_positive_finite_number <- function(value, option_name) {
  if (
    length(value) != 1L ||
      !is.numeric(value) ||
      is.na(value) ||
      !is.finite(value) ||
      value <= 0
  ) {
    mostr_abort(
      "Option `",
      option_name,
      "` must be a positive finite number."
    )
  }
  as.double(value)
}

validate_option_positive_integer <- function(value, option_name) {
  if (
    length(value) != 1L ||
      !is.numeric(value) ||
      is.na(value) ||
      !is.finite(value) ||
      value < 1 ||
      value != trunc(value) ||
      value > .Machine$integer.max
  ) {
    mostr_abort(
      "Option `",
      option_name,
      "` must be a positive whole number."
    )
  }
  as.integer(value)
}

validate_option_positive_integer_or_null <- function(value, option_name) {
  if (is.null(value)) {
    return(NULL)
  }
  tryCatch(
    validate_option_positive_integer(value, option_name),
    mostr_error = function(e) {
      mostr_abort(
        "Option `",
        option_name,
        "` must be a positive whole number or NULL."
      )
    }
  )
}

validate_option_logical_flag <- function(value, option_name) {
  if (!is.logical(value) || length(value) != 1L || is.na(value)) {
    mostr_abort(
      "Option `",
      option_name,
      "` must be TRUE or FALSE."
    )
  }
  value
}

.mostr_options <- list(
  max_batched_design_rows = list(
    default = 5e4,
    validate = validate_option_non_negative_number
  ),
  second_order_working_bytes = list(
    default = 32 * 1024^2,
    validate = validate_option_positive_finite_number
  ),
  execution_plan_max_bytes = list(
    default = 256 * 1024^2,
    validate = validate_option_positive_number
  ),
  delta_max_bytes = list(
    default = 256 * 1024^2,
    validate = validate_option_positive_finite_number
  ),
  posterior_working_bytes = list(
    default = 256 * 1024^2,
    validate = validate_option_positive_finite_number
  ),
  max_sops_draw_cells = list(
    default = 5e7,
    validate = validate_option_positive_number
  ),
  borm_chunk_size = list(
    default = NULL,
    validate = validate_option_positive_integer_or_null
  ),
  borm_avg_chunk_size = list(
    default = NULL,
    validate = validate_option_positive_integer_or_null
  ),
  use_r_engine = list(
    default = FALSE,
    validate = validate_option_logical_flag
  ),
  threads = list(
    default = 1L,
    validate = validate_option_positive_integer
  )
)

mostr_option <- function(name, call = rlang::caller_env()) {
  name <- validate_mostr_key(name, names(.mostr_options), "option", call)
  spec <- .mostr_options[[name]]
  option_name <- paste0("mostr.", name)
  value <- getOption(option_name, spec$default)
  spec$validate(value, option_name)
}

.mostr_state_keys <- c(
  "refit_coefficients_only"
)

.mostr_state <- new.env(parent = emptyenv())
.mostr_state$refit_coefficients_only <- FALSE

mostr_state <- function(name, call = rlang::caller_env()) {
  name <- validate_mostr_key(name, .mostr_state_keys, "state", call)
  .mostr_state[[name]]
}

with_mostr_state <- function(name, value, expr, call = rlang::caller_env()) {
  name <- validate_mostr_key(name, .mostr_state_keys, "state", call)
  previous <- .mostr_state[[name]]
  .mostr_state[[name]] <- value
  on.exit(.mostr_state[[name]] <- previous, add = TRUE)
  expr
}
