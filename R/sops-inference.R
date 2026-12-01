# SOP inference dispatcher and simulation engine.

#' Inference for State Occupation Probabilities and Time Summaries
#'
#' Adds confidence intervals to SOP, average-time, and comparison objects using
#' analytical delta, simulation-based, or bootstrap methods. The default is
#' multivariate-normal coefficient simulation. Objects produced from
#' `rmsb::blrm()` and `engine = "bmostr"` models already contain posterior
#' uncertainty, so non-delta calls return them unchanged. `method = "delta"` is
#' supported only for frequentist `"orm"` and `"vglm"` fits and errors for
#' `"mostr"`, `"blrm"`, and `"bmostr"` objects.
#'
#' @param x A result with one row per profile, from [sops()] (`markov_sops`),
#'   [state_time()] (`markov_state_time`), or [comparisons()]
#'   (`markov_comparisons`), or an average, from [avg_sops()]
#'   (`markov_avg_sops`), [avg_state_time()] (`markov_avg_state_time`), or
#'   [avg_comparisons()] (`markov_avg_comparisons`). SOPs from
#'   [interpolate_sops()] are refused, because inference is computed at the
#'   visits: run `inferences()` first and interpolate its result, as in
#'   `interpolate_sops(inferences(x), time_map = )`.
#' @param method Character. Inference method:
#'   \itemize{
#'     \item `"mvn"`: Multivariate-normal coefficient draws.
#'     \item `"delta"`: Deterministic analytical delta-method inference (for
#'       `"orm"` and `"vglm"` full proportional-odds fits only; use `"mvn"`,
#'       `"bootstrap"`, or `"fwb"` for `engine = "mostr"`).
#'     \item `"bootstrap"`: Ordinary patient-level refit bootstrap.
#'     \item `"fwb"`: Fractional weighted refits using fixed exponential
#'       patient weights.
#'   }
#' @param n_draws Number of simulation draws (for simulation) or bootstrap
#'   iterations (for bootstrap). Default is 1000. Must be a single whole number
#'   of at least 2; `method = "delta"` does not use it. For `blrm` SOP objects this
#'   argument is ignored; rerun `sops()`/`avg_sops()` with `n_draws` and `seed`
#'   to change posterior draws.
#' @param vcov For `method = "delta"`, `"conditional"` treats prediction or
#'   standardization covariates as fixed; `"unconditional"` includes their
#'   sampling variability and its cross-term with coefficient estimation.
#'   `NULL` (the default) selects unconditional inference for averages and
#'   conditional inference for results with one row per profile. Results for
#'   each profile, from `sops()`, [state_time()], or [comparisons()], support
#'   only conditional inference, because they do not average over sampled
#'   patients. A complete, named
#'   coefficient covariance matrix selects conditional inference and overrides
#'   the model covariance. Character choices are available only for delta
#'   inference; other methods retain their existing matrix/`NULL` behavior.
#'   Averages whose `variables` set the starting state (the previous-state
#'   variable, usually `yprev`) support only conditional variance; see Details.
#' @param cluster Optional patient-cluster specification. For analytical
#'   conditional and unconditional variance estimates, supply a
#'   vector aligned with the fitting rows or a one-sided formula selecting a
#'   stored fitting-data column. Otherwise the model's stored `id_var` is used;
#'   fitting rows are never treated as implicit clusters. The clusters must be
#'   the patients: each fitting row gets its patient, in the order the rows
#'   were fitted. When the fit stores its patient-ID column, a `cluster` that
#'   groups the rows differently, such as sites or one cluster per row, is an
#'   error. For unconditional
#'   inference, the cluster labels must match the stored starting-profile patient
#'   IDs exactly.
#' @param workers Number of parallel workers or threads. If `NULL` (default) or
#'   `1`, runs strictly single-threaded (`1` thread, with no OpenMP threads or
#'   background R processes spawned), which prevents CPU oversubscription when
#'   running many independent simulations in parallel with `future`. If `> 1`,
#'   fast `"mvn"` runs (for `"mostr"`, `"orm"`, and `"vglm"` models) and
#'   batched `"mostr"` bootstrap/FWB runs parallelize across draws using up to
#'   `workers` C++ OpenMP threads (capped by `OMP_NUM_THREADS` and
#'   `OMP_THREAD_LIMIT`) without spawning R worker processes, while other
#'   bootstrap/FWB and fallback paths distribute draws across `workers` R
#'   workers (each forced single-threaded).
#' @param conf_level Confidence level for intervals (default 0.95). For `blrm`
#'   SOP objects this argument is ignored; rerun `sops()`/`avg_sops()` with
#'   `conf_level` to change posterior intervals.
#' @param seed Optional integer seed. The caller's complete RNG state is
#'   restored on exit.
#' @param conf_type Type of frequentist confidence interval. `"auto"` uses
#'   percentile intervals for draw-based methods, componentwise logit-delta
#'   intervals for SOP probabilities, and identity-scale Wald intervals for
#'   analytical comparisons and average times:
#'   \itemize{
#'     \item `"auto"`: Method-appropriate default.
#'     \item `"perc"`: Percentile-based intervals from the simulation
#'       distribution.
#'     \item `"wald"`: Uses simulation standard errors with normal quantiles.
#'     \item `"logit"`: Componentwise logit-delta limits for probabilities;
#'       available only with `method = "delta"` on SOP objects.
#'   }
#' @param null The value each estimate is tested against. A test adds three
#'   columns: the Wald `statistic`; its two-sided normal `p.value`; and the
#'   `s.value`, \eqn{-\log_2(p)}, which expresses the evidence against the
#'   null in bits.
#'   \itemize{
#'     \item `"auto"` (the default): tests [comparisons()] and
#'       [avg_comparisons()] results against
#'       "no effect", which is 0 for `comparison = "difference"` and 1 for
#'       `comparison = "ratio"`. SOPs and average times have no natural null
#'       value, so they are not tested.
#'     \item A single finite number: tests every estimate against that value.
#'       Ratio comparisons cannot be tested against 0.
#'     \item `NULL`: no test.
#'   }
#'   The test is on the scale of the interval, so that p < 0.05 exactly when
#'   the 95% interval excludes the null:
#'   \itemize{
#'     \item Wald intervals (`conf_type = "wald"`, and the delta method for
#'       comparisons and average times): the statistic is
#'       (estimate - `null`) / `std.error`. A ratio is tested on the ratio
#'       scale with its own standard error.
#'     \item Logit intervals (the default for SOPs with `method = "delta"`):
#'       the statistic is \eqn{(\mathrm{logit}(p) - \mathrm{logit}(p_0)) / s},
#'       where \eqn{p} is the estimate, \eqn{p_0} the null, and
#'       \eqn{s = \mathrm{SE}/(p(1 - p))} the standard error of
#'       \eqn{\mathrm{logit}(p)}, the quantity the interval is built from.
#'       `null` must be strictly between 0 and 1. `std.error` stays on the
#'       probability scale.
#'     \item Percentile intervals (the default for `method = "mvn"`,
#'       `"bootstrap"` and `"fwb"`): no test, as in the marginaleffects
#'       package. A test based on the draws' standard deviation can reject
#'       the null while the percentile interval contains it, or the reverse.
#'       Supplying a number for `null` gives a warning. Use
#'       `conf_type = "wald"` for a p-value; with `return_draws = TRUE`,
#'       [get_draws()] returns the draws for any other summary.
#'   }
#'   Bayesian `blrm` results are never tested; supplying a number for them
#'   gives a warning.
#' @param return_draws Logical. If `TRUE`, stores individual simulation or
#'   bootstrap draws as an attribute. Extract with [get_draws()]. Delta
#'   inference never stores draws. Default is `TRUE`.
#' @param use_coefstart Logical. If `TRUE`, each refit of
#'   `method = "bootstrap"` or `"fwb"` starts from the original fit's
#'   coefficients, which can speed up convergence. Only models fitted with
#'   `engine = "vglm"` accept starting coefficients, so `TRUE` is an error for
#'   other models and for `method = "mvn"` or `"delta"`, which do not refit.
#'   Default is `FALSE`. See "Starting values in refits" in Details.
#'
#' @return The input object with added columns:
#'   \item{conf.low}{Lower confidence bound}
#'   \item{conf.high}{Upper confidence bound}
#'   \item{std.error}{Standard error from analytical delta propagation,
#'     simulation, or bootstrap}
#'
#'   When a null value is tested (by default, for [comparisons()] and
#'   [avg_comparisons()] results with a Wald interval),
#'   the object also has `statistic`, `p.value`, and `s.value` columns; see
#'   `null`.
#'
#'   A ratio whose reference value is 0 is `Inf`, or undefined (`NaN`) when
#'   the compared value is 0 too. Infinite draws count in a percentile
#'   interval, so `conf.high` can be `Inf`, and the standard error of such an
#'   estimate is `NA`. Undefined draws are left out of the interval, with a
#'   warning that gives their number. They occur in the ordinary bootstrap
#'   when a resample has no patient in a rare state, such as death in a small
#'   trial.
#'
#'   A comparison of a variable that the model doesn't use (see `variables`
#'   in [avg_comparisons()]) is 0 for a difference, or 1 for a ratio, whatever
#'   the coefficients are, so it has no uncertainty. For such results every
#'   method returns `NA` in all of these columns except `estimate`, as the
#'   marginaleffects package does. Predictions under such a variable, from
#'   [sops()], [avg_sops()], [state_time()], or [avg_state_time()], are
#'   ordinary predictions and keep their standard errors.
#'
#'   For simulation and bootstrap methods, `return_draws = TRUE` also stores a
#'   `"draws"` attribute containing all individual draws. Delta results instead
#'   store a low-rank `"analytical"` attribute and never store draws. For
#'   per-profile results from `sops()`, [state_time()], and [comparisons()]
#'   evaluated on the stored prediction cohort, FWB draws include the
#'   draw-specific `fwb_weight` column.
#'
#' @details
#' ## Analytical Delta Method
#'
#' `method = "delta"` differentiates the first-order full
#' proportional-odds SOP recursion on the model's complete raw-coefficient
#' scale. With `vcov = "conditional"`, covariance is propagated as
#' \eqn{G V_\beta G^\top}, where \eqn{\beta} contains all model coefficients,
#' \eqn{G} contains derivatives of the reported estimates with respect to
#' \eqn{\beta^\top}, evaluated at the fitted coefficients \eqn{\hat\beta},
#' and \eqn{V_\beta} is their estimated covariance matrix. Rows of \eqn{G}
#' correspond to estimates and columns to coefficients. For a simple patient
#' average, \eqn{G = \bar G = n^{-1}\sum_{i=1}^n G_i}, where \eqn{G_i}
#' contains patient \eqn{i}'s prediction derivatives and \eqn{n} is the number
#' of patients. An explicit covariance matrix passed
#' as `vcov` overrides the model covariance for conditional inference.
#'
#' `vcov = "conditional"` accounts for uncertainty in the estimated model
#' coefficients while treating the patients' starting states and covariates
#' used for prediction or averaging as given.
#' `vcov = "unconditional"` is the default for averaged results and is available
#' only for the patients stored with the fitted model. It also accounts for
#' variation in which patients are sampled from the population, including its
#' association with coefficient estimation from those same patients. Thus it
#' estimates uncertainty in the population average. The calculation combines
#' each patient's deviation from the average prediction with their contribution
#' to coefficient estimation, then divides the sample covariance of these
#' combined contributions by the number of patients. The sample covariance
#' uses the usual divisor of one less than the number of patients; the model's
#' `type` and `cadjust` corrections are not applied again.
#' User-supplied prediction cohorts require `vcov = "conditional"`;
#' unavailable unconditional inference errors rather than silently falling back.
#' A custom covariance matrix always selects conditional inference because
#' unconditional inference requires fitted-model scores and sensitivity.
#' Every included patient must contribute at least one usable likelihood
#' transition and have exactly one complete model-stored starting profile. The
#' starting profile may have a missing first transition response; its ID,
#' predictors, scheduled starting time, and previous state must be observed.
#' Unconditional variance is not available for models fitted with case weights
#' (`weights` in [mostm()]) with any engine, because its calculation has not
#' been checked with weights; this includes the default `vcov = NULL` for
#' averages. Nor is it available for penalized `orm` fits, because their
#' patients' contributions to coefficient estimation have not been shown to
#' account for the penalty. Both kinds of fit still give conditional variance
#' with `vcov = "conditional"`.
#'
#' Analytical covariance is patient-cluster robust: it groups the fitting rows
#' by the `id_var` column named in [mostm()], or by the patient IDs given in
#' `cluster`. Multiway or otherwise non-patient cluster structures are not
#' currently supported.
#' Patient-cluster robustness protects variance estimation against
#' within-patient score correlation; it does not remove bias from a misspecified
#' transition model, informative observation process, or Markov assumption.
#' `mostr_fit` (`engine = "mostr"`) and `blrm` models are not supported by the
#' analytical delta method; use `method = "mvn"`, `"bootstrap"`, or `"fwb"` for
#' `engine = "mostr"`.
#'
#' ## Simulation Method
#'
#' The simulation method works as follows:
#' 1. Extract the fitted coefficient vector \eqn{\hat\beta} and its estimated
#'    covariance matrix \eqn{V_\beta}.
#' 2. Generate `n_draws` coefficient vectors from the multivariate normal
#'    distribution \eqn{\mathcal{N}(\hat\beta, V_\beta)} (`method = "mvn"`).
#' 3. For each draw, replace model coefficients and compute SOPs
#' 4. Compute confidence intervals from the empirical distribution
#'
#' This works for both individual-level (`sops()`) and averaged (`avg_sops()`)
#' SOPs.
#'
#' ## Bootstrap Method
#'
#' The bootstrap method refits the model on bootstrap-weighted data:
#' 1. Sample patient IDs with replacement (`method = "bootstrap"`) or draw
#'    exponential patient weights normalized to mean 1 (`method = "fwb"`)
#' 2. Refit the model on the bootstrap sample by calling [mostm()] again with
#'    the original engine and arguments. A state that no sampled patient was
#'    ever in is left out of that refit, and the other states keep their
#'    labels (see below)
#' 3. Compute SOPs using G-computation
#' 4. Compute percentile-based confidence intervals
#' Bootstrap refits always resample the full longitudinal data (all time
#' points) that [mostm()] stored on the fitted model.
#' These are the rows used for fitting, after any `subset`, together with their
#' fitting weights, so every refit uses the same data rules as the original
#' fit. For `engine = "mostr"` models fitted with `s()` or `non_po`, bootstrap
#' and FWB refits keep the fitted spline/state basis and hold REML smoothing
#' parameters fixed at their full-sample estimates by default for speed and
#' coefficient alignment across draws; set
#' `options(mostr.bootstrap_refit_sp = TRUE)` to re-estimate smoothing
#' parameters inside every resample. Models not fitted with [mostm()] cannot be
#' used for refit bootstraps. The prediction rows are separate: supplying
#' `newdata` to `sops()` or `avg_sops()` changes which patient profiles are
#' predicted, not which data are refitted.
#' Standard bootstrap is intentionally limited to marginal `avg_sops()` objects
#' because ordinary resampling can drop outcome-state support needed by fixed
#' individual prediction rows. For averages within `by` groups, a resample can
#' also leave out every patient of a small group, and that resample would then
#' have no estimate for the group. `inferences()` checks the resamples before
#' refitting and stops if any resample lacks a group; the fractional weighted
#' bootstrap keeps every patient in every refit and has no such gaps.
#'
#' In the same way, an ordinary resample can leave out every patient who was
#' ever in a rare state. The refit of that resample doesn't know the state, so
#' in that draw the state's occupancy probability is 0, as it is in a resample
#' where no patient visits it. The refit also has no estimate for moving out
#' of the state, so it cannot predict for a profile that starts there. With
#' `newdata`, each draw predicts the same supplied profiles, so
#' before refitting `inferences()` checks that every resample holds every
#' state that a profile starts in as a previous state (`yprev`, and for
#' second-order models also the state two visits back). If one does not, it
#' stops, naming the state and the number of resamples that lack it. Use
#' `method = "fwb"` then, or remove those profiles from `newdata`. Without
#' `newdata`, each draw predicts its own resampled patients, so their starting
#' states are always present. Each of these patients starts from their row at
#' the `first_followup_time` of [mostm()], as in the point estimate, whether
#' time is numeric, a factor or character.
#'
#' A resample can also hold patients who start in a state while nobody in it
#' moves into that state. The refit's outcome states are those that occur as
#' outcomes in the resample, so the refit still predicts the patients who
#' start in the state, and the state's occupancy probability is 0 in that
#' draw. This is the estimate from that resample, and keeping such draws
#' matters: leaving them out would remove exactly the draws in which the
#' probability is 0 and move the lower confidence bound up. Second-order
#' models can't yet predict from a starting state that never occurs as an
#' outcome, so for them `inferences()` checks the resamples before refitting
#' and stops, naming the state and the number of such resamples; use
#' `method = "fwb"` then. It also stops before refitting when a model fitted
#' with explicit `constraints` (`engine = "vglm"`) meets a resample that lacks
#' an outcome state, because the constraint matrices have one row per
#' cut-point of the full model and do not fit a refit with fewer cut-points.
#'
#' A draw whose refit or prediction fails, for example because the model
#' cannot be fitted to that resample, is left out with a warning that says
#' why. A final warning then says how many of the draws failed, because the
#' confidence intervals rest on the remaining draws only.
#'
#' ## Parallelism and Threading
#' By default (`workers = NULL` or `workers = 1`), `inferences()` runs strictly
#' single-threaded without spawning OpenMP threads or background processes, so
#' calling `mostm()` and `inferences()` inside parallel `future` simulation
#' loops does not oversubscribe CPU cores. Setting `workers > 1` runs compiled
#' `"mvn"` batches (for `"mostr"`, `"orm"`, and `"vglm"` models) and batched
#' `"mostr"` bootstrap/FWB refits and predictions across up to `workers` C++
#' OpenMP threads (respecting `OMP_NUM_THREADS` and `OMP_THREAD_LIMIT`) without
#' spawning R worker processes; other bootstrap, FWB, and fallback paths
#' distribute draws across `workers` R worker processes and force
#' single-threaded C++ execution inside each worker to prevent nested
#' parallelism. Single-call fitting, prediction, and draw-reduction steps
#' default to `1` thread unless `options(mostr.threads = k)` is set. Set
#' `options(mostr.fast_path = FALSE)` to disable all optimized fitting,
#' prediction, MVN, bootstrap/FWB, and draw-reduction paths and run the
#' standard reference implementation instead; see [mostr_options].
#'
#' Fractional weighted bootstrap keeps every row in
#' the refit data with positive patient-level weights, so it is available for
#' individual `sops()` objects. The same holds for [comparisons()] results,
#' which also support `method = "mvn"`. For
#' FWB, the same patient weights used for
#' refitting are used for marginal or subgroup averaging. Stored-data
#' `sops()` draws and stored-data [comparisons()] draws expose the patient
#' weight as `fwb_weight`;
#' averaging each draw's comparisons with these weights reproduces the
#' [avg_comparisons()] draws. `avg_sops()` uses the weights internally and
#' returns already averaged draws.
#' Prediction data for such per-profile draw output must not already contain a
#' column named `fwb_weight`, because that name is reserved for bootstrap draw
#' weights.
#'
#' For marginal `avg_sops()` objects built from user-supplied `newdata`, the
#' supplied patients' starting states and covariates are treated as given.
#' This also applies to `sops(newdata = ...)`. FWB uses the
#' data stored on the fitted model for refit uncertainty, but does
#' not attach or apply draw weights to the supplied prediction profiles because
#' those rows cannot be assumed to align with the bootstrap patients.
#'
#' This holds even when `newdata` holds the very patients the model was
#' fitted to. Both calls below refit the model to resamples of the stored
#' data, so both reflect the uncertainty of the coefficients; they differ in
#' whom each draw predicts for:
#'
#' * `avg_sops(fit)` predicts, in each draw, the patients of that resample,
#'   so the draws also vary in which starting states and covariates are
#'   averaged over. Its intervals match unconditional variance.
#' * `avg_sops(fit, newdata = profiles)` predicts the same profiles in every
#'   draw, so their starting states and covariates are held fixed. Its
#'   intervals match conditional variance and are narrower.
#'
#' In one simulated trial (200 patients, 400 draws) with `newdata` set to the
#' fitted patients' own starting rows, the standard errors with `newdata` were
#' a median of 0.82 times those without it, and 0.23 times for an early visit
#' whose probability depends mostly on the starting state. Leave out `newdata`
#' to include the variation between patients; supply it to describe fixed
#' profiles. A profile that starts in a state that some resample lacks has
#' no prediction in that draw, so `inferences()` then stops and suggests
#' `method = "fwb"`.
#'
#' ## Starting values in refits
#'
#' Starting values are the coefficient values from which the fitting algorithm
#' begins its search. They can come from `use_coefstart = TRUE` (the original
#' fit's coefficients) or from a `coefstart` argument you passed to
#' [mostm()]; both need `engine = "vglm"`. A refit uses them only when its bootstrap
#' sample contains
#' every outcome state. When a state is missing, the refit has fewer intercepts
#' than the original model, so the starting values no longer fit and the model
#' is refitted without any. If a refit with starting values fails, for example
#' because a covariate level is absent from the sample, it is retried once
#' without them.
#'
#' Refits do not use an rms `datadist`. A `datadist` you have set with
#' `options(datadist = ...)` is ignored during the refits and left as it is.
#'
#' Choosing conditional or unconditional analytical variance changes the
#' standard errors and confidence intervals, not the point estimates.
#'
#' ## Setting the Starting State
#'
#' When `variables` in [avg_sops()], [avg_state_time()], or [avg_comparisons()] sets
#' the previous-state variable, for example
#' `variables = list(yprev = c("1", "2"))`, every patient starts in the set
#' state in each scenario. The same holds for a second-order model when
#' `variables` sets the state two visits back (the `p2_var` column, for
#' example `variables = list(ypprev = c("1", "2"))`). Real-time summaries then start from that state
#' rather than from the patients' observed starting states. Such results
#' support only conditional variance: use `method = "delta"` with
#' `vcov = "conditional"` (or a coefficient covariance matrix), or
#' `method = "mvn"`. Unconditional delta inference and the bootstrap and FWB
#' methods error, because they also account for which
#' patients were sampled, and that calculation is not supported once the
#' starting state is set. [state_time()] and [comparisons()] results are not
#' averaged over
#' patients, so with a set starting state they keep the conditional delta,
#' MVN, and FWB methods.
#'
#' @seealso [avg_sops()], [sops()], [get_draws()],
#'   [robcov_vglm()], [set_coef()], [mostr_options]
#'
#' @examples
#' # 200 simulated patients followed for 14 days. States 1 and 2 are outside
#' # hospital, states 3 to 7 in hospital, and state 8, death, is absorbing.
#' trajectories <- sim_markov("actt2", n_patients = 200, times = 1:14, seed = 1)
#' model_data <- prepare_markov_data(trajectories, absorb = 8)
#' fit <- mostm(
#'   ordered(y) ~ yprev + splines::ns(time, 3) + tx,
#'   data = model_data,
#'   id_var = "id",
#'   absorb = "8"
#' )
#'
#' # Average effect of treatment on the expected days outside hospital over
#' # days 1 to 14
#' days_home <- avg_comparisons(
#'   fit,
#'   variables = list(tx = c(0, 1)),
#'   estimand = "time_in_state",
#'   state_sets = list(home = c("1", "2")),
#'   times = 1:14
#' )
#'
#' # 20 draws of the coefficients from their multivariate normal
#' # distribution; use 1000 or more in an analysis
#' inferences(days_home, method = "mvn", n_draws = 20, seed = 1)
#'
#' \donttest{
#' # Fractional weighted bootstrap: refits the model 10 times with random
#' # weights for the patients
#' inferences(days_home, method = "fwb", n_draws = 10, seed = 1)
#'
#' # Analytical delta method (supported for engine = "orm" and "vglm")
#' if (requireNamespace("VGAM", quietly = TRUE)) {
#'   fit_vglm <- mostm(
#'     ordered(y) ~ yprev + splines::ns(time, 3) + tx,
#'     data = model_data,
#'     id_var = "id",
#'     absorb = "8",
#'     engine = "vglm"
#'   )
#'   days_home_vglm <- avg_comparisons(
#'     fit_vglm,
#'     variables = list(tx = c(0, 1)),
#'     estimand = "time_in_state",
#'     state_sets = list(home = c("1", "2")),
#'     times = 1:14
#'   )
#'   inferences(days_home_vglm, method = "delta")
#'   inferences(days_home_vglm, method = "delta", vcov = "conditional")
#' }
#' }
#'
#' @seealso [get_draws()] to extract individual draws from any inference method
#'
#' @export
inferences <- function(
  x,
  method = "mvn",
  n_draws = 1000,
  vcov = NULL,
  cluster = NULL,
  workers = NULL,
  seed = NULL,
  conf_level = 0.95,
  conf_type = "auto",
  null = "auto",
  return_draws = TRUE,
  use_coefstart = FALSE
) {
  if (identical(method, "score_bootstrap")) {
    mostr_abort(
      "The score bootstrap (`method = \"score_bootstrap\"`) was removed from ",
      "mostr. Use `method = \"mvn\"`, `\"delta\"`, `\"bootstrap\"`, or `\"fwb\"`."
    )
  }
  method <- match.arg(method, choices = inferences_public_methods())
  check_use_coefstart(use_coefstart, attr(x, "model"), method)
  inferences_internal(
    x = x,
    method = method,
    n_draws = n_draws,
    vcov = vcov,
    cluster = cluster,
    workers = workers,
    seed = seed,
    conf_level = conf_level,
    conf_type = conf_type,
    null = null,
    return_draws = return_draws,
    use_coefstart = use_coefstart
  )
}

inferences_public_methods <- function() {
  c("mvn", "delta", "bootstrap", "fwb")
}

# Internal entry point to every inference method. Package code that runs
# inference on an intermediate result (for example, the SOPs behind an
# average time) calls this so that the method of the outer call is kept.
inferences_internal <- function(
  x,
  method = "mvn",
  n_draws = 1000,
  vcov = NULL,
  cluster = NULL,
  workers = NULL,
  seed = NULL,
  conf_level = 0.95,
  conf_type = "auto",
  null = "auto",
  return_draws = TRUE,
  use_coefstart = FALSE
) {
  with_sop_fallback_notification_scope({
    with_local_seed(seed, {
      inferences_impl(
        x = x,
        method = method,
        n_draws = n_draws,
        vcov = vcov,
        cluster = cluster,
        workers = workers,
        conf_level = conf_level,
        conf_type = conf_type,
        null = null,
        return_draws = return_draws,
        use_coefstart = use_coefstart
      )
    })
  })
}

inferences_impl <- function(
  x,
  method,
  n_draws,
  vcov,
  cluster,
  workers,
  conf_level,
  conf_type,
  null,
  return_draws,
  use_coefstart
) {
  # --- Input Validation ---
  if (
    !inherits(
      x,
      c(
        "markov_avg_sops",
        "markov_sops",
        "markov_avg_state_time",
        "markov_state_time",
        "markov_avg_comparisons",
        "markov_comparisons"
      )
    )
  ) {
    mostr_abort(
      "inferences() requires a 'markov_avg_sops', 'markov_sops', ",
      "'markov_avg_state_time', 'markov_state_time', 'markov_avg_comparisons', ",
      "or 'markov_comparisons' object. ",
      "Got: ",
      paste(class(x), collapse = ", ")
    )
  }
  # Inference replays the visit SOPs and matches their draws to the rows of
  # `x` by `time`. Interpolated rows are on the real-time scale, so only rows
  # whose day equals some visit number found draws, and those were another
  # visit's: the bootstrap and FWB returned wrong intervals without warning,
  # and MVN and delta stopped with messages about misaligned cells (#58).
  if (inherits(x, "markov_interpolated_sops")) {
    mostr_abort(
      "`inferences()` cannot be applied to SOPs already interpolated with ",
      "`interpolate_sops()`, because their rows are on the real-time scale ",
      "and inference is computed at the visits. Run `inferences()` on the ",
      "visit SOPs first and interpolate the result: ",
      "`interpolate_sops(inferences(x), time_map = )`.",
      if (is_bayesian_markov_model(attr(x, "model"))) {
        paste0(
          " For a Bayesian model, the SOPs already carry posterior intervals, ",
          "and `interpolate_sops()` recomputes them from the stored ",
          "posterior draws."
        )
      }
    )
  }

  conf_level <- validate_conf_level(conf_level)
  null_requested <- !is.null(null) && !identical(null, "auto")
  null <- resolve_inference_null(null, x)
  method <- match.arg(
    method,
    choices = c("mvn", "delta", "bootstrap", "fwb")
  )

  conf_type <- match.arg(
    conf_type,
    choices = c("auto", "perc", "wald", "logit")
  )
  if (identical(conf_type, "auto")) {
    conf_type <- if (!identical(method, "delta")) {
      "perc"
    } else if (
      inherits(
        x,
        c(
          "markov_comparisons",
          "markov_avg_comparisons",
          "markov_state_time",
          "markov_avg_state_time"
        )
      )
    ) {
      "wald"
    } else {
      "logit"
    }
  }

  if (!identical(method, "delta") && is.character(vcov)) {
    mostr_abort(
      "Character `vcov` choices are only available with `method = \"delta\"`."
    )
  }
  if (!identical(method, "delta") && identical(conf_type, "logit")) {
    mostr_abort(
      "`conf_type = \"logit\"` is only available with `method = \"delta\"`."
    )
  }

  # A result passed in again keeps nothing of its earlier inference run, so
  # every method below starts from the estimates. Bayesian (`blrm`, `bmostr`)
  # results are left as they are: their intervals and draws come from the
  # posterior.
  if (!is_bayesian_markov_model(attr(x, "model"))) {
    x <- clear_inference_results(x)
  }

  if (identical(method, "delta")) {
    if (is_bayesian_markov_model(attr(x, "model"))) {
      model_lbl <- if (inherits(attr(x, "model"), "bmostr_fit")) "bmostr" else "blrm"
      mostr_abort(
        "Analytical delta inference is not available for `",
        model_lbl,
        "` models; use the posterior intervals returned by `sops()`, ",
        "`avg_sops()`, `avg_comparisons()`, or `avg_state_time()`."
      )
    }
    covariance <- delta_resolve_vcov(x, vcov)
    target <- covariance$target
    vcov <- covariance$vcov
    result <- if (inherits(x, c("markov_comparisons", "markov_state_time"))) {
      inferences_delta_profile_results(
        object = x,
        target = target,
        vcov = vcov,
        cluster = cluster,
        conf_level = conf_level,
        conf_type = conf_type
      )
    } else if (inherits(x, "markov_avg_state_time")) {
      inferences_delta_avg_time(
        object = x,
        target = target,
        vcov = vcov,
        cluster = cluster,
        conf_level = conf_level,
        conf_type = conf_type
      )
    } else if (inherits(x, "markov_avg_comparisons")) {
      inferences_delta_comparisons(
        object = x,
        target = target,
        vcov = vcov,
        cluster = cluster,
        conf_level = conf_level,
        conf_type = conf_type
      )
    } else {
      inferences_delta_sops(
        object = x,
        target = target,
        vcov = vcov,
        cluster = cluster,
        conf_level = conf_level,
        conf_type = conf_type
      )
    }
    return(drop_unused_comparison_uncertainty(
      add_null_test(result, null, warn = null_requested)
    ))
  }

  if (is_bayesian_markov_model(attr(x, "model"))) {
    if (null_requested) {
      warning(
        "Wald null tests are not computed for Bayesian posterior outputs.",
        call. = FALSE
      )
    }
    return(x)
  }

  # Every draw-based method (mvn, bootstrap, fwb) passes here; the delta
  # method and `blrm` results returned above and never use `n_draws`. One draw
  # gives no spread, so the smallest number accepted is 2.
  if (
    !is.numeric(n_draws) ||
      length(n_draws) != 1L ||
      !is.finite(n_draws) ||
      n_draws != round(n_draws) ||
      n_draws < 2
  ) {
    mostr_abort("`n_draws` must be a single whole number of at least 2.")
  }

  if (
    method %in% c("bootstrap", "fwb") &&
      sets_starting_state(x)
  ) {
    stop_starting_state_conditional_only(x)
  }

  if (inherits(x, "markov_avg_state_time")) {
    result <- inferences_avg_time(
      object = x,
      method = method,
      n_draws = n_draws,
      vcov = vcov,
      cluster = cluster,
      workers = workers,
      conf_level = conf_level,
      conf_type = conf_type,
      return_draws = return_draws,
      use_coefstart = use_coefstart
    )
  } else if (inherits(x, c("markov_comparisons", "markov_state_time"))) {
    result <- inferences_profile_results(
      object = x,
      method = method,
      n_draws = n_draws,
      vcov = vcov,
      workers = workers,
      conf_level = conf_level,
      conf_type = conf_type,
      return_draws = return_draws,
      use_coefstart = use_coefstart
    )
  } else if (inherits(x, "markov_avg_comparisons")) {
    result <- inferences_avg_comparisons(
      object = x,
      method = method,
      n_draws = n_draws,
      vcov = vcov,
      cluster = cluster,
      workers = workers,
      conf_level = conf_level,
      conf_type = conf_type,
      return_draws = return_draws,
      use_coefstart = use_coefstart
    )
  } else if (method == "mvn") {
    result <- inferences_simulation(
      object = x,
      n_draws = n_draws,
      vcov = vcov,
      conf_level = conf_level,
      conf_type = conf_type,
      workers = workers,
      return_draws = return_draws
    )
  } else {
    result <- inferences_bootstrap(
      object = x,
      method = method,
      n_boot = n_draws,
      workers = workers,
      conf_level = conf_level,
      conf_type = conf_type,
      return_draws = return_draws,
      use_coefstart = use_coefstart
    )
  }

  result <- normalize_inference_result(
    result,
    method = method,
    n_draws = n_draws,
    conf_level = conf_level,
    conf_type = conf_type,
    return_draws = return_draws
  )
  drop_unused_comparison_uncertainty(
    add_null_test(result, null, warn = null_requested)
  )
}

# `"auto"` tests comparisons against "no effect": 0 for differences, 1 for
# ratios. Other objects have no natural null, so `"auto"` skips the test.
resolve_inference_null <- function(null, x) {
  if (is.character(null) && !identical(null, "auto")) {
    mostr_abort(
      "`null` must be \"auto\", NULL, or a single finite numeric value."
    )
  }
  comparison <- if (
    inherits(x, c("markov_avg_comparisons", "markov_comparisons"))
  ) {
    attr(x, "comparison_args")$comparison %||%
      unique(as.character(x$comparison))
  }
  if (identical(null, "auto")) {
    return(switch(
      comparison %||% "none",
      difference = 0,
      ratio = 1,
      NULL
    ))
  }
  if (identical(comparison, "ratio") && is.numeric(null) && isTRUE(null == 0)) {
    mostr_abort("Ratio comparisons cannot be tested against `null = 0`.")
  }
  null
}

normalize_inference_result <- function(
  x,
  method,
  n_draws,
  conf_level,
  conf_type,
  return_draws
) {
  primary_class <- class(x)[1]
  attr(x, "method") <- method
  attr(x, "n_draws") <- n_draws
  attr(x, "conf_level") <- conf_level
  attr(x, "conf_type") <- conf_type
  if (!isTRUE(return_draws)) {
    attr(x, "draws") <- NULL
  }
  x <- order_estimate_columns(x)
  class(x) <- c(primary_class, "data.frame")
  x
}

# =============================================================================
# SIMULATION-BASED INFERENCE (MVN)
# =============================================================================

#' Simulation-Based Inference Using Multivariate Normal
#'
#' Internal function that implements MVN simulation-based inference for SOPs.
#' Draws coefficient vectors from a multivariate normal distribution centered
#' at the point estimates with the (robust) variance-covariance matrix.
#'
#' @param object A `markov_avg_sops` or `markov_sops` object.
#' @param n_draws Number of simulation draws.
#' @param vcov Custom variance-covariance matrix (optional, overrides model vcov).
#' @param conf_level Confidence level.
#' @param conf_type Type of confidence interval ("perc" or "wald").
#' @param workers Number of parallel workers. If NULL or 1, uses sequential
#'   processing. If > 1, uses parallel processing.
#' @param return_draws Store individual draws?
#'
#' @return The input object with added confidence intervals.
#'
#' @keywords internal
inferences_simulation <- function(
  object,
  n_draws,
  vcov,
  conf_level,
  conf_type,
  workers,
  return_draws
) {
  # --- 1. Extract Stored Attributes ---
  model <- attr(object, "model")
  newdata_pred <- attr(object, "newdata_pred")
  call_args <- attr(object, "call_args")
  avg_args <- attr(object, "avg_args")

  settings <- markov_result_settings(object)
  y_levels <- settings$y_levels

  # For avg_sops objects
  is_avg <- inherits(object, "markov_avg_sops")

  if (is_avg) {
    variables <- avg_args$variables
    by <- avg_args$by
    times <- avg_args$times
  } else {
    # For individual sops objects: one row per profile, never averaged
    times <- call_args$times
    variables <- NULL
    by <- NULL
  }

  # --- 2. Prepare Prediction Data (COMPUTED ONCE) ---
  if (is_avg) {
    # For avg_sops: the stored prediction data hold the profiles once per
    # counterfactual scenario
    grid <- create_counterfactual_grid(variables)
    n_cf <- nrow(grid)
    if (nrow(newdata_pred) %% n_cf != 0L) {
      mostr_abort(
        "Stored prediction data is not aligned with counterfactual grid."
      )
    }
    n_each <- nrow(newdata_pred) / n_cf
  } else {
    # For individual sops: use data directly
    grid <- NULL
    n_cf <- 1
    n_each <- nrow(newdata_pred)
  }

  # --- 3. Generate Coefficient Draws ---
  beta_draws <- generate_sop_coefficient_draws(
    model = model,
    n_draws = n_draws,
    vcov = vcov
  )

  if (is_avg) {
    group_cols <- c("time", "state", names(variables))
    if (!is.null(by)) {
      group_cols <- unique(c(group_cols, by))
    }
  } else {
    group_cols <- c("rowid", "time", "state")
  }
  object_keys <- sop_draw_cell_key(object, group_cols)

  # --- 4. From one draw of the coefficients to its SOPs ---
  # orm and vglm fits first try the factorized C++ batch engine (evaluating all
  # D draws in one OpenMP-parallel call, gated on `options(mostr.fast_path)`).
  # Otherwise they fall back to the compiled per-draw execution plan or R engine.
  model_chk <- if (inherits(model, "robcov_vglm")) model$vglm_fit else model
  fast_res <- inferences_simulation_fast(
    object = object,
    model_chk = model_chk,
    beta_draws = beta_draws,
    newdata_pred = newdata_pred,
    is_avg = is_avg,
    grid = grid,
    variables = variables,
    by = by,
    times = times,
    settings = settings,
    n_cf = n_cf,
    n_each = n_each,
    group_cols = group_cols,
    object_keys = object_keys,
    workers = workers,
    conf_level = conf_level,
    conf_type = conf_type,
    return_draws = return_draws
  )
  if (!is.null(fast_res)) {
    return(fast_res)
  }

  start_context <- markov_start_prediction_context(
    model = model,
    newdata_pred = newdata_pred,
    settings = settings,
    newdata_supplied = isTRUE(attr(object, "newdata_supplied")),
    base_newdata = attr(object, "newdata_orig")
  )
  plan_newdata <- if (!is.null(start_context)) {
    markov_expand_start_rows(newdata_pred, start_context, settings$p_var)
  } else {
    newdata_pred
  }
  execution_plan <- NULL
  if (
    inherits(model_chk, c("mostr_fit", "vglm", "orm")) &&
      !inherits(model_chk, "blrm") &&
      !mostr_is_nonpo_fit(model_chk)
  ) {
    execution_plan <- tryCatch(
      compile_sop_execution_plan(
        model = model_chk,
        newdata = plan_newdata,
        times = times,
        settings = settings
      ),
      error = function(e) {
        notify_sop_r_engine_fallback(conditionMessage(e))
        NULL
      }
    )
  }
  # Both versions of draw_coefs() and draw_sops() take arguments of the same
  # name: R CMD check notes local functions defined twice with different
  # arguments. `coefs_i` is the coefficients of draw i, as effective
  # coefficients for the compiled plan or as a model with them set.
  if (!is.null(execution_plan)) {
    draw_coefs <- function(i) {
      list(
        beta = beta_draws[i, ],
        effective = get_effective_coefs(model_chk, beta = beta_draws[i, ])
      )
    }
    draw_sops <- function(coefs_i) {
      raw <- run_sop_execution_plan(execution_plan, coefs_i$effective)
      if (!is.null(start_context)) {
        markov_collapse_start_sops(
          raw,
          model = model,
          context = start_context,
          theta = coefs_i$beta
        )
      } else {
        raw
      }
    }
    failed <- "markov_msm_run"
  } else {
    draw_coefs <- function(i) set_coef(model, beta_draws[i, ])
    draw_sops <- function(coefs_i) {
      predict_markov_sops(
        model = coefs_i,
        newdata = newdata_pred,
        times = times,
        settings = settings,
        .start_context = start_context
      )
    }
    failed <- "soprob_markov"
  }

  need_draw_anchors <- is_avg &&
    isTRUE(return_draws) &&
    !is.null(start_context) &&
    identical(start_context$mode, "updated")
  anchor_baseline <- if (need_draw_anchors) {
    baseline_rows_for_anchor(object)
  } else {
    NULL
  }

  analysis_fn <- function(i) {
    coefs_i <- draw_coefs(i)
    sops_array <- tryCatch(
      draw_sops(coefs_i),
      error = function(e) {
        rethrow_crossed_thresholds(e)
        warning(failed, " failed in draw ", i, ": ", e$message)
        return(NULL)
      }
    )
    if (is.null(sops_array)) {
      return(NULL)
    }

    result <- if (is_avg) {
      marginalize_sops_array(
        sops_array = sops_array,
        grid = grid,
        times = times,
        y_levels = y_levels,
        variables = variables,
        n_cf = n_cf,
        n_each = n_each,
        by = by,
        newdata = newdata_pred
      )
    } else {
      # One row per profile: the array as a data frame.
      array_to_df_individual(sops_array, times, y_levels, newdata_pred)
    }
    packed <- pack_sop_draw_result(result, group_cols, object_keys)
    if (need_draw_anchors) {
      model_i <- if (inherits(coefs_i, "list") && !is.null(coefs_i$beta)) {
        set_coef(model, coefs_i$beta)
      } else {
        coefs_i
      }
      attr(packed, "baseline_anchor") <- empirical_baseline_anchor_from_data(
        x = object,
        baseline = anchor_baseline,
        baseline_time = 0,
        model = model_i
      )
    }
    packed
  }

  # --- 5. Apply Across All Draws ---
  sim_results <- apply_sop_simulation_draws(
    n_draws = nrow(beta_draws),
    analysis_fn = analysis_fn,
    workers = workers,
    packages = c(bootstrap_worker_packages(model), "mostr")
  )

  # --- 6. Combine fixed-order draw cells ---
  successful_ids <- which(!vapply(sim_results, is.null, logical(1)))
  sim_results <- sim_results[successful_ids]

  if (length(sim_results) == 0) {
    mostr_abort("All simulation draws failed.")
  }

  baseline_anchor_draws <- if (need_draw_anchors) {
    combine_baseline_anchor_draws(
      lapply(sim_results, attr, "baseline_anchor"),
      successful_ids
    )
  } else {
    NULL
  }

  draw_values <- do.call(rbind, sim_results)

  # --- 7. Compute Confidence Intervals ---
  summary_stats <- summarize_sop_draw_matrix(
    draw_values = draw_values,
    conf_level = conf_level,
    conf_type = conf_type,
    point_estimates = object$estimate
  )

  # --- 8. Attach summaries by the already-known cell order ---
  final_result <- object
  final_result$conf.low <- summary_stats$conf.low
  final_result$conf.high <- summary_stats$conf.high
  final_result$std.error <- summary_stats$std.error

  final_result <- restore_sops_attrs(final_result, object)
  attr(final_result, "n_successful") <- length(sim_results)

  if (return_draws) {
    attr(final_result, "draws") <- sop_draw_matrix_to_df(
      draw_values,
      object,
      successful_ids
    )
    if (!is.null(baseline_anchor_draws)) {
      attr(final_result, "baseline_anchor_draws") <- baseline_anchor_draws
    }
  }

  final_result
}

sop_draw_cell_key <- function(data, group_cols) {
  missing <- setdiff(group_cols, names(data))
  if (length(missing)) {
    mostr_abort(
      "SOP draw cells are missing: ",
      paste(missing, collapse = ", "),
      "."
    )
  }
  key <- do.call(
    paste,
    c(lapply(data[, group_cols, drop = FALSE], as.character), sep = "\r")
  )
  if (anyDuplicated(key)) {
    mostr_abort("SOP draw cell identifiers are not unique.")
  }
  key
}

pack_sop_draw_result <- function(result, group_cols, object_keys) {
  result_keys <- sop_draw_cell_key(result, group_cols)
  index <- match(object_keys, result_keys)
  if (anyNA(index)) {
    mostr_abort("A simulation draw did not return every requested SOP cell.")
  }
  result$estimate[index]
}

# Interval and standard error of each column of `draw_values` [draw, cell],
# from the same summary of one cell's draws as `compute_ci_from_draws()`.
summarize_sop_draw_matrix <- function(
  draw_values,
  conf_level,
  conf_type,
  point_estimates
) {
  if (mostr_use_fast_path()) {
    return(summarize_sop_draw_matrix_fast(
      draw_values = draw_values,
      conf_level = conf_level,
      conf_type = conf_type,
      point_estimates = point_estimates,
      n_threads = mostr_resolve_threads(use_option = TRUE)
    ))
  }
  stats <- apply(
    draw_values,
    2L,
    draw_summary_function(validate_conf_level(conf_level), conf_type)
  )
  # A Wald interval is centred at the point estimate.
  center <- if (identical(conf_type, "perc")) 0 else point_estimates
  lower <- center + stats["conf.low", ]
  upper <- center + stats["conf.high", ]
  standard_error <- stats["std.error", ]
  data.frame(
    conf.low = as.numeric(lower),
    conf.high = as.numeric(upper),
    std.error = as.numeric(standard_error)
  )
}

sop_draw_matrix_to_df <- function(draw_values, object, draw_ids) {
  metadata_cols <- setdiff(names(object), inference_columns())
  metadata <- as.data.frame(object)[, metadata_cols, drop = FALSE]
  n_cells <- nrow(metadata)
  idx <- rep.int(seq_len(n_cells), times = length(draw_ids))
  # Build the repeated data.frame column-wise to avoid `[.data.frame`
  # allocating and deduplicating millions of character row names.
  if (all(vapply(metadata, function(col) is.null(dim(col)), logical(1)))) {
    out <- lapply(metadata, function(col) col[idx])
    out$estimate <- as.vector(t(draw_values))
    out$draw_id <- rep(draw_ids, each = n_cells)
    attr(out, "row.names") <- .set_row_names(length(idx))
    class(out) <- "data.frame"
    return(out)
  }
  out <- metadata[idx, , drop = FALSE]
  out$estimate <- as.vector(t(draw_values))
  out$draw_id <- rep(draw_ids, each = n_cells)
  rownames(out) <- NULL
  out
}

warn_fixed_profile_bootstrap_weights <- function(engine) {
  warning(
    "User-supplied `newdata` is treated as fixed standardization profiles; ",
    engine,
    " baseline weights have been set to NULL and profiles will be averaged ",
    "equally.",
    call. = FALSE
  )
}

warn_fixed_profile_draw_weights <- function(engine) {
  warning(
    "User-supplied `newdata` is treated as fixed prediction profiles; ",
    engine,
    " draw weights were not attached because prediction rows cannot be ",
    "assumed to align with bootstrap clusters.",
    call. = FALSE
  )
}
