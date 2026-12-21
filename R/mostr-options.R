# User-facing documentation of the package options. The defaults and
# validators live in `.mostr_options` (`R/mostr-constants.R`) and are read
# through `mostr_option()`. Keep the values below in step with `.mostr_options`.

#' Package options for computation and memory limits
#'
#' mostr provides package options that control parallel execution, engine
#' selection, and memory bounds for large calculations. The defaults suit most
#' analyses; change them only when a calculation is too slow or runs out of
#' memory. The options in the first section change only how the work is split,
#' never the results. The others stop a calculation or move it to a different
#' engine when a limit is reached.
#'
#' Set an option with [options()] before the call and restore it afterwards,
#' as in the example. Sizes in bytes are easiest to write as multiples of
#' `1024^2` (one MiB).
#'
#' @section Options that change only how the work is split:
#' \describe{
#'   \item{`mostr.threads`}{Default `1L` thread. Sets the maximum number of
#'     OpenMP threads used by compiled prediction and draw-summary kernels in
#'     single calls, clamped by `OMP_NUM_THREADS` and `OMP_THREAD_LIMIT`.
#'     Keeping the default of `1L` ensures that running many independent
#'     simulations in parallel (for example via `future`) does not oversubscribe
#'     CPU cores. For [inferences()], pass `workers` explicitly
#'     (`workers = NULL` or `1` stays strictly single-threaded). Results are
#'     identical regardless of thread count.}
#'   \item{`mostr.max_batched_design_rows`}{Default `5e4` rows. For each visit,
#'     the state occupancy probabilities need one design row for every profile
#'     and every state a participant can be in before the visit. Up to this many
#'     rows per visit, mostr builds them in one batch; above it, one previous
#'     state at a time, which is faster and needs less memory for large
#'     problems. The results are identical either way.}
#'   \item{`mostr.second_order_working_bytes`}{Default `32 * 1024^2` (32 MiB).
#'     The working memory per piece in the R engine's second-order recursion,
#'     which works through the pairs of states at the last two visits a few at
#'     a time. Peak memory is about six times this value. Larger values give
#'     no measurable speed-up. The results are identical for any value.}
#'   \item{`mostr.borm_chunk_size`}{Default `NULL` (automatic). For
#'     `rmsb::borm()` fits, the number of posterior draws processed together in
#'     [sops()] and other individual-profile calculations. When `NULL`, the
#'     group size is chosen from `mostr.posterior_working_bytes`. Setting a
#'     positive whole number overrides that size without changing the results.}
#'   \item{`mostr.borm_avg_chunk_size`}{Default `NULL` (automatic). For
#'     `rmsb::borm()` fits, the number of posterior draws processed together in
#'     [avg_sops()] and other averaged calculations. When `NULL`, the group
#'     size is chosen from `mostr.posterior_working_bytes` (or defaults to `50`
#'     in diagnostic calculations). Setting a positive whole number overrides
#'     that size without changing the results.}
#' }
#'
#' @section Options that stop a calculation or change its method:
#' \describe{
#'   \item{`mostr.execution_plan_max_bytes`}{Default `256 * 1024^2` (256 MiB).
#'     The compiled engine keeps the design matrices of all visits in memory
#'     when they fit within this limit. Above it, point-estimate predictions
#'     stream through the compiled C++ engine one visit (or profile chunk) at a
#'     time, giving the same results with bounded memory, while delta-method
#'     inference stops with an error. MVN simulation inference streams draws in
#'     chunks bounded by `mostr.posterior_working_bytes` instead.}
#'   \item{`mostr.delta_max_bytes`}{Default `256 * 1024^2` (256 MiB). The
#'     largest single block of memory that delta-method inference
#'     ([inferences()] with `method = "delta"`) may request: the derivatives
#'     of each estimate with respect to each model coefficient and their
#'     workspaces. A calculation that would need more stops with an error that
#'     gives the size it needs. Requesting fewer rows, for example fewer
#'     `times`, or averaging with [avg_sops()] instead of keeping one row per
#'     profile, reduces this memory.}
#'   \item{`mostr.posterior_working_bytes`}{Default `256 * 1024^2` (256 MiB).
#'     Working-memory budget used to batch posterior draws for `rmsb::borm()`
#'     fits and to chunk deduplicated profiles during per-profile frequentist
#'     MVN and Bayesian `borm` calculations ([sops()], [state_time()], and
#'     [comparisons()] with `return_draws = FALSE`). Smaller values use less
#'     memory and produce identical results.}
#'   \item{`mostr.max_sops_draw_cells`}{Default `5e7` values, about 400 MB.
#'     Caps `draws x result rows` kept in memory when materialized per-profile
#'     draw storage is requested (`return_draws = TRUE` for frequentist MVN or
#'     `rmsb::borm()` fits, or unchunked per-profile bootstrap/FWB inference).
#'     When `return_draws = FALSE`, per-profile frequentist MVN and Bayesian
#'     `borm` calls deduplicate and chunk profiles within
#'     `mostr.posterior_working_bytes` instead of storing a full draw matrix.
#'     A call that would exceed this limit stops with an error. Use
#'     `return_draws = FALSE`, pass `ci = FALSE`, use fewer `n_draws`, or
#'     average with [avg_sops()], [avg_state_time()], or [avg_comparisons()]
#'     before raising it.}
#'   \item{`mostr.use_r_engine`}{Default `FALSE`. By default, `orm`, `vglm`,
#'     and `borm` models compute state occupancy probabilities with the
#'     compiled C++ engine. Setting `options(mostr.use_r_engine = TRUE)` forces
#'     the step-by-step pure-R engine instead, which produces the same
#'     probabilities more slowly and is intended for direct C++-versus-R
#'     verification checks.}
#' }
#'
#' These limits count the largest numeric arrays only. The fitted model, the
#' prediction data, temporary copies made by R and other overhead need memory
#' as well, so a calculation can use more memory than any one limit even when
#' every check passes. Raise a limit only after checking that the reported
#' size fits comfortably in the available memory.
#'
#' @name mostr_options
#' @aliases mostr.max_batched_design_rows
#' @aliases mostr.second_order_working_bytes
#' @aliases mostr.execution_plan_max_bytes
#' @aliases mostr.delta_max_bytes
#' @aliases mostr.posterior_working_bytes
#' @aliases mostr.max_sops_draw_cells
#' @aliases mostr.borm_chunk_size
#' @aliases mostr.borm_avg_chunk_size
#' @aliases mostr.use_r_engine
#' @aliases mostr.threads
#' @seealso [inferences()], [sops()], [avg_sops()]
#' @examples
#' # Allow posterior draw batching to use up to 512 MiB, then restore the
#' # previous setting.
#' old_options <- options(mostr.posterior_working_bytes = 512 * 1024^2)
#' options(old_options)
NULL

# Parse a positive integer thread cap from `OMP_NUM_THREADS` or
# `OMP_THREAD_LIMIT`. OpenMP allows comma-separated nested levels (for example
# "4,2"); the first value governs the outermost parallel region.
mostr_parse_omp_env <- function(var) {
  raw <- trimws(Sys.getenv(var, unset = ""))
  if (!nzchar(raw)) {
    return(NA_integer_)
  }
  first <- trimws(strsplit(raw, ",", fixed = TRUE)[[1L]][1L])
  val <- suppressWarnings(as.integer(first))
  if (length(val) != 1L || is.na(val) || val < 1L) {
    return(NA_integer_)
  }
  val
}

mostr_omp_env_cap <- function() {
  caps <- c(
    mostr_parse_omp_env("OMP_NUM_THREADS"),
    mostr_parse_omp_env("OMP_THREAD_LIMIT")
  )
  caps <- caps[!is.na(caps)]
  if (length(caps) == 0L) {
    return(NA_integer_)
  }
  as.integer(min(caps))
}

# Resolve the C++ OpenMP thread count for a mostr call.
#
# - When `workers` is provided (or `use_option = FALSE`, used by `inferences()`):
#     * `workers = NULL` or `workers = 1` -> `1L` (strictly single-threaded).
#     * `workers > 1` -> `min(as.integer(floor(workers)), omp_env_cap)`.
# - When `workers = NULL` and `use_option = TRUE`:
#     * Defaults to `1L` unless `options(mostr.threads = k)` is set, clamped
#       against `OMP_NUM_THREADS` and `OMP_THREAD_LIMIT`.
mostr_resolve_threads <- function(workers = NULL, use_option = FALSE) {
  cap <- mostr_omp_env_cap()
  if (!is.null(workers)) {
    if (
      !is.numeric(workers) ||
        length(workers) != 1L ||
        is.na(workers) ||
        !is.finite(workers) ||
        workers < 1
    ) {
      mostr_abort("`workers` must be `NULL` or a positive number.")
    }
    n <- as.integer(floor(workers))
    if (n <= 1L) {
      return(1L)
    }
    if (!is.na(cap)) {
      n <- min(n, cap)
    }
    return(max(1L, n))
  }

  if (!isTRUE(use_option)) {
    return(1L)
  }

  n <- mostr_option("threads")
  if (!is.na(cap)) {
    n <- min(n, cap)
  }
  max(1L, n)
}

# Run `expr` with `options(mostr.threads = 1L)` inside parallel R workers so
# nested OpenMP parallelism never oversubscribes CPU cores.
mostr_with_single_thread <- function(expr) {
  old <- options(mostr.threads = 1L)
  on.exit(options(old), add = TRUE)
  force(expr)
}
