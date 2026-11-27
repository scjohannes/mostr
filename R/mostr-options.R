# User-facing documentation of the package options, fast-path switch, and
# centralized threading helpers. The defaults live where each option is read:
# `getOption("mostr.<name>", <default>)`. Keep the values below in step with
# those calls.

#' Options that control performance, threading, and memory limits
#'
#' mostr splits large calculations into pieces so that memory stays bounded,
#' uses compiled factorized prediction, MVN, and bootstrap fast paths by
#' default for `"mostr"`, `"orm"`, and `"vglm"` models, and runs
#' single-threaded by default so parallel simulation workflows do not
#' oversubscribe CPU cores. These options let you toggle the optimized fast
#' paths, set the thread count for single-call compiled operations, and adjust
#' memory limits. The defaults suit most analyses; change them only when a
#' calculation is too slow, runs out of memory, or when you want to compare the
#' optimized path against the standard reference implementation. The first group
#' of options changes only how work is computed or threaded, never the results.
#' The others stop a calculation, or move it to a slower method, when it would
#' need more memory than the limit.
#'
#' Set an option with [options()] before the call and restore it afterwards,
#' as in the example. Sizes in bytes are easiest to write as multiples of
#' `1024^2` (one MiB).
#'
#' @section Options that change only how the work is computed or threaded:
#' \describe{
#'   \item{`mostr.fast_path`}{Default `TRUE`. Master switch for mostr's
#'     compiled fast paths across `"mostr"`, `"orm"`, and `"vglm"` fits:
#'     sufficient-statistics row compression in [mostm()], profile
#'     deduplication, factorized C++ SOP recursion, batched C++ MVN and
#'     bootstrap/FWB refitting and SOP accumulation, and compiled draw
#'     reduction across [sops()], [avg_sops()], [state_time()],
#'     [avg_state_time()], [comparisons()], [avg_comparisons()], and
#'     [inferences()]. Setting `options(mostr.fast_path = FALSE)` disables all
#'     of these fast paths and reverts to the standard reference implementation
#'     so you can compare results directly. Any value other than `TRUE` or
#'     `FALSE` stops with an error.}
#'   \item{`mostr.threads`}{Default `1L` thread. Sets the maximum number of
#'     OpenMP threads used by single-call model fitting ([mostm()]), compiled
#'     prediction, and draw-reduction steps, clamped by `OMP_NUM_THREADS` and
#'     `OMP_THREAD_LIMIT`. Keeping the default of `1L` ensures that running many
#'     independent simulations in parallel (for example via `future`) does not
#'     oversubscribe CPU cores. For [inferences()] and
#'     [bootstrap_model_coefs()], pass `workers` explicitly (`workers = NULL` or
#'     `1` stays strictly single-threaded; `workers > 1` parallelizes across
#'     draws). Results are identical regardless of thread count.}
#'   \item{`mostr.max_batched_design_rows`}{Default `5e4` rows. For each visit,
#'     the state occupancy probabilities need one design row for every profile
#'     and every state a patient can be in before the visit. Up to this many
#'     rows per visit, mostr builds them in one batch; above it, one previous
#'     state at a time, which is faster and needs less memory for large
#'     problems. The results are identical either way.}
#'   \item{`mostr.second_order_working_bytes`}{Default `32 * 1024^2` (32 MiB).
#'     The working memory per piece in the R engine's second-order recursion,
#'     which works through the pairs of states at the last two visits a few at
#'     a time. Peak memory is about six times this value. Larger values give
#'     no measurable speed-up. The results are identical for any value.}
#' }
#'
#' @section Options that stop a calculation or change its method:
#' \describe{
#'   \item{`mostr.execution_plan_max_bytes`}{Default `256 * 1024^2` (256 MiB).
#'     The compiled engine keeps the design matrices of all visits in memory.
#'     When they would need more than this, predictions use the R engine
#'     instead, which gives the same results more slowly (about 3.6 times
#'     slower for MVN inference in one measurement), and delta-method
#'     inference stops with an error.}
#'   \item{`mostr.delta_max_bytes`}{Default `256 * 1024^2` (256 MiB). The
#'     largest single block of memory that delta-method inference
#'     ([inferences()] with `method = "delta"`) may request: the derivatives
#'     of each estimate with respect to each model coefficient, their
#'     workspaces, and covariance blocks requested with [stats::vcov()]. A
#'     calculation that would need more stops with an error that gives the
#'     size it needs. Requesting fewer rows, for example fewer `times`, or
#'     averaging with [avg_sops()] instead of keeping one row per profile,
#'     reduces this memory.}
#'   \item{`mostr.posterior_working_bytes`}{Default `256 * 1024^2` (256 MiB).
#'     For `rmsb::blrm()` fits, posterior draws are processed in groups whose
#'     working memory stays below this value. Smaller values use less memory
#'     and, in measurements, cost no time.}
#'   \item{`mostr.max_sops_draw_cells`}{Default `5e7` values, about 400 MB.
#'     With `rmsb::blrm()` fits, [sops()] and [comparisons()] keep one value
#'     per posterior draw, profile, visit and state. A call that would keep
#'     more stops with an error. Use fewer `n_draws`, or average with
#'     [avg_sops()] or [avg_comparisons()], before raising it.}
#' }
#'
#' These limits count the largest numeric arrays only. The fitted model, the
#' prediction data, temporary copies made by R and other overhead need memory
#' as well, so a calculation can use more memory than any one limit even when
#' every check passes. Raise a limit only after checking that the reported
#' size fits comfortably in the available memory.
#'
#' @name mostr_options
#' @aliases mostr.fast_path
#' @aliases mostr.threads
#' @aliases mostr.max_batched_design_rows
#' @aliases mostr.second_order_working_bytes
#' @aliases mostr.execution_plan_max_bytes
#' @aliases mostr.delta_max_bytes
#' @aliases mostr.posterior_working_bytes
#' @aliases mostr.max_sops_draw_cells
#' @seealso [mostm()], [inferences()], [sops()], [avg_sops()], [state_time()],
#'   [avg_state_time()], [comparisons()], [avg_comparisons()]
#' @examples
#' # Disable the compiled fast path to compare against the standard reference
#' # implementation, then restore the previous setting.
#' old_options <- options(mostr.fast_path = FALSE)
#' options(old_options)
#'
#' # Allow delta-method inference to use up to 512 MiB, then restore.
#' old_options <- options(mostr.delta_max_bytes = 512 * 1024^2)
#' options(old_options)
NULL

# Global opt-out switch for the compiled factorized prediction, profile
# deduplication, and fast draw-reduction paths.
mostr_use_fast_path <- function() {
  opt <- getOption("mostr.fast_path", TRUE)
  if (!is.logical(opt) || length(opt) != 1L || is.na(opt)) {
    mostr_abort("Option `mostr.fast_path` must be `TRUE` or `FALSE`.")
  }
  isTRUE(opt)
}

# Parse positive integer cap from `OMP_NUM_THREADS` / `OMP_THREAD_LIMIT`.
# OpenMP allows comma-separated nested levels (e.g. "4,2"); the first value
# governs the outermost parallel region.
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

# Resolve the C++ OpenMP thread count for a `mostr` call.
#
# - When `workers` is provided (or `use_option = FALSE`, used by `inferences()`
#   and `bootstrap_model_coefs()`):
#     * `workers = NULL` or `workers = 1` -> `1L` (strictly single-threaded).
#     * `workers > 1` -> `min(as.integer(floor(workers)), omp_env_cap)`.
# - When `workers = NULL` and `use_option = TRUE` (used by single-call
#   prediction and draw-reduction functions):
#     * Defaults to `1L` unless the user explicitly sets
#       `options(mostr.threads = k)` (positive integer), clamped by
#       `OMP_NUM_THREADS` / `OMP_THREAD_LIMIT`.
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

  opt <- getOption("mostr.threads", 1L)
  if (
    is.null(opt) ||
      !is.numeric(opt) ||
      length(opt) != 1L ||
      is.na(opt) ||
      !is.finite(opt) ||
      opt < 1
  ) {
    return(1L)
  }
  n <- as.integer(floor(opt))
  if (!is.na(cap)) {
    n <- min(n, cap)
  }
  max(1L, n)
}

# Run `expr` with `options(mostr.threads = 1L)` inside `future` R workers (or
# fallback draws) so nested OpenMP parallelism never occurs.
mostr_with_single_thread <- function(expr) {
  old <- options(mostr.threads = 1L)
  on.exit(options(old), add = TRUE)
  force(expr)
}
