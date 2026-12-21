# SOP inference dispatcher and simulation engine.

#' Inference for State Occupancy Probabilities and Time Summaries
#'
#' Adds confidence intervals to SOP, average-time, and comparison objects using
#' simulation-based, analytical delta, or bootstrap methods. The default is
#' multivariate-normal coefficient simulation (`method = "mvn"`). Objects
#' produced from `rmsb::borm()` models already contain posterior uncertainty, so
#' non-delta calls return them unchanged. `method = "delta"` is frequentist-only
#' and errors for `borm` objects.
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
#'     \item `"mvn"`: Multivariate-normal coefficient draws (the default).
#'     \item `"delta"`: Deterministic analytical delta-method inference.
#'     \item `"bootstrap"`: Ordinary participant-level refit bootstrap.
#'     \item `"fwb"`: Fractional weighted refits using fixed exponential
#'       participant weights.
#'   }
#' @param n_draws Number of simulation draws (for `method = "mvn"`) or
#'   bootstrap iterations (for `"bootstrap"` and `"fwb"`). `NULL` (the default)
#'   uses `4096` low-discrepancy multivariate normal draws for `method = "mvn"`
#'   and `1000` resamples for `"bootstrap"` and `"fwb"`. Pass a single whole
#'   number of at least 2 to choose another draw count; `method = "delta"` does
#'   not use it. For `borm` SOP objects this argument is ignored; rerun
#'   `sops()`/`avg_sops()` with `n_draws` and `seed` to change posterior draws.
#' @param vcov For `method = "delta"`, `"conditional"` treats prediction or
#'   standardization covariates as fixed; `"unconditional"` includes their
#'   sampling variability and its cross-term with coefficient estimation.
#'   `NULL` (the default) selects unconditional inference for averages and
#'   conditional inference for results with one row per profile. Results for
#'   each profile, from `sops()`, [state_time()], or [comparisons()], support
#'   only conditional inference, because they do not average over sampled
#'   participants. A complete, named
#'   coefficient covariance matrix selects conditional inference and overrides
#'   the model covariance. Character choices are available only for delta
#'   inference; for `method = "mvn"`, supply `NULL` (uses the model's stored
#'   participant-cluster robust covariance) or a named coefficient covariance
#'   matrix. Averages whose `variables` set the starting state (the
#'   previous-state variable, usually `yprev`) support only conditional
#'   variance; see Details.
#' @param cluster Optional participant-cluster specification. For analytical
#'   conditional and unconditional variance estimates (`method = "delta"`),
#'   supply a vector aligned with the fitting rows or a one-sided formula
#'   selecting a stored fitting-data column. Otherwise the model's stored
#'   `id_var` is used; fitting rows are never treated as implicit clusters. The
#'   clusters must be the participants: each fitting row gets its participant,
#'   in the order the rows were fitted. When the fit stores its participant-ID
#'   column, a `cluster` that groups the rows differently, such as sites or one
#'   cluster per row, is an error. For unconditional inference, the cluster
#'   labels must match the stored starting-profile participant IDs exactly.
#' @param workers Number of parallel workers. If NULL (default) or 1, uses
#'   sequential processing. If > 1, uses parallel processing with that many
#'   workers.
#' @param conf_level Confidence level for intervals (default 0.95). For `borm`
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
#'     \item `"perc"`: Percentile-based intervals from the simulation or
#'       bootstrap distribution.
#'     \item `"wald"`: Uses analytical, simulation, or bootstrap standard errors
#'       with normal quantiles.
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
#'   Bayesian `borm` results are never tested; supplying a number for them
#'   gives a warning.
#' @param return_draws Logical. If `TRUE`, stores individual simulation or
#'   bootstrap draws as an attribute. Extract with [get_draws()]. Delta
#'   inference never stores draws. Default is `FALSE`.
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
#'   when a resample has no participant in a rare state, such as death in a small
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
#'   store internal analytical metadata and never store draws. For
#'   per-profile results from `sops()`, [state_time()], and [comparisons()]
#'   evaluated on the stored prediction cohort, FWB draws include the
#'   draw-specific `fwb_weight` column.
#'
#'   For `method = "mvn"`, the returned object also carries attributes
#'   `n_draws` (total simulation draws evaluated), `n_successful` (draws kept),
#'   and `n_crossed_draws` (draws dropped because predicted cut-points
#'   crossed).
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
#' correspond to estimates and columns to coefficients. For a simple
#' participant average, \eqn{G = \bar G = n^{-1}\sum_{i=1}^n G_i}, where
#' \eqn{G_i} contains participant \eqn{i}'s prediction derivatives and \eqn{n}
#' is the number of participants. An explicit covariance matrix passed
#' as `vcov` overrides the model covariance for conditional inference.
#'
#' `vcov = "conditional"` accounts for uncertainty in the estimated model
#' coefficients while treating the participants' starting states and covariates
#' used for prediction or averaging as given.
#' `vcov = "unconditional"` is the default for averaged results and is available
#' only for the participants stored with the fitted model. It also accounts for
#' variation in which participants are sampled from the population, including
#' its association with coefficient estimation from those same participants.
#' Thus it estimates uncertainty in the population average. The calculation
#' combines each participant's deviation from the average prediction with their
#' contribution to coefficient estimation, then divides the sample covariance
#' of these combined contributions by the number of participants. The sample
#' covariance uses the usual divisor of one less than the number of
#' participants; the model's `type` and `cadjust` corrections are not applied
#' again. User-supplied prediction cohorts require `vcov = "conditional"`;
#' unavailable unconditional inference errors rather than silently falling back.
#' A custom covariance matrix always selects conditional inference because
#' unconditional inference requires fitted-model scores and sensitivity.
#' Every included participant must contribute at least one usable likelihood
#' transition and have exactly one complete model-stored starting profile. The
#' starting profile may have a missing first transition response; its ID,
#' predictors, scheduled starting time, and previous state must be observed.
#' Unconditional variance is not available for models fitted with case weights
#' (`weights` in [mostm()]) with any engine, because its calculation has not
#' been checked with weights; this includes the default `vcov = NULL` for
#' averages. Nor is it available for penalized `orm` fits, because their
#' participants' contributions to coefficient estimation have not been shown to
#' account for the penalty. Both kinds of fit still give conditional variance
#' with `vcov = "conditional"`.
#'
#' Analytical covariance is participant-cluster robust: it groups the fitting
#' rows by the `id_var` column named in [mostm()], or by the participant IDs
#' given in `cluster`. Multiway or otherwise non-participant cluster structures
#' are not currently supported. Participant-cluster robustness protects
#' variance estimation against within-participant score correlation; it does
#' not remove bias from a misspecified transition model, informative
#' observation process, or Markov assumption. `borm` models are not supported
#' by the analytical method.
#'
#' ## Simulation Method
#'
#' The simulation method works as follows:
#' 1. Extract the fitted coefficient vector \eqn{\hat\beta} and its estimated
#'    covariance matrix \eqn{V_\beta}.
#' 2. Generate `n_draws` (default `4096`) coefficient vectors from the
#'    multivariate normal distribution \eqn{\mathcal{N}(\hat\beta, V_\beta)}
#'    (`method = "mvn"`) using a single correlation-scaled PCA-ordered
#'    hash-scrambled Sobol' sequence, which reduces Monte Carlo variance
#'    relative to independent pseudo-random draws while remaining unbiased
#'    across independent calls (`seed = NULL` draws a fresh scramble key from
#'    R's RNG; pass `seed` or call [set.seed()] for exact reproducibility).
#' 3. For each draw, compute the requested SOPs, time totals, or comparisons
#'    and summarize their empirical distribution. Any draw whose predicted
#'    cut-points cross (yielding negative state probabilities) is dropped with a
#'    warning reporting the number and percentage of dropped draws; if fewer
#'    than 2 valid draws remain, the call aborts with an error. For per-profile
#'    outputs with `return_draws = FALSE`, identical profiles are deduplicated
#'    and processed in chunks sized to `mostr.posterior_working_bytes` using the
#'    same coefficient draws across chunks.
#'
#' This works for individual-level ([sops()], [state_time()], [comparisons()])
#' and averaged ([avg_sops()], [avg_state_time()], [avg_comparisons()]) results.
#'
#' ## Bootstrap Method
#'
#' The bootstrap method refits the model on bootstrap-weighted data:
#' 1. Sample participant IDs with replacement (`method = "bootstrap"`) or draw
#'    exponential participant weights normalized to mean 1 (`method = "fwb"`)
#' 2. Refit the model on the bootstrap sample by calling [mostm()] again with
#'    the original engine and arguments. A state that no sampled participant was
#'    ever in is left out of that refit, and the other states keep their
#'    labels (see below)
#' 3. Compute SOPs using G-computation
#' 4. Compute percentile-based confidence intervals
#' Bootstrap refits always resample the full longitudinal data (all time
#' points) that [mostm()] stored on the fitted model.
#' These are the rows used for fitting, after any `subset`, together with their
#' fitting weights, so every refit uses the same data rules as the original
#' fit. Models not fitted with [mostm()] cannot be
#' used for refit bootstraps. The prediction rows are separate: supplying
#' `newdata` to `sops()` or `avg_sops()` changes which participant profiles are
#' predicted, not which data are refitted.
#' Standard bootstrap is intentionally limited to marginal `avg_sops()` objects
#' because ordinary resampling can drop outcome-state support needed by fixed
#' individual prediction rows. For averages within `by` groups, a resample can
#' also leave out every participant of a small group, and that resample would then
#' have no estimate for the group. `inferences()` checks the resamples before
#' refitting and stops if any resample lacks a group; the fractional weighted
#' bootstrap keeps every participant in every refit and has no such gaps.
#'
#' In the same way, an ordinary resample can leave out every participant who was
#' ever in a rare state. The refit of that resample doesn't know the state, so
#' in that draw the state's occupancy probability is 0, as it is in a resample
#' where no participant visits it. The refit also has no estimate for moving out
#' of the state, so it cannot predict for a profile that starts there. With
#' `newdata`, each draw predicts the same supplied profiles, so
#' before refitting `inferences()` checks that every resample holds every
#' state that a profile starts in as a previous state (`yprev`, and for
#' second-order models also the state two visits back). If one does not, it
#' stops, naming the state and the number of resamples that lack it. Use
#' `method = "fwb"` then, or remove those profiles from `newdata`. Without
#' `newdata`, each draw predicts its own resampled participants, so their starting
#' states are always present. Each of these participants starts from their row at
#' the `first_followup_time` of [mostm()], as in the point estimate, whether
#' time is numeric, a factor or character.
#'
#' A resample can also hold participants who start in a state while nobody in it
#' moves into that state. The refit's outcome states are those that occur as
#' outcomes in the resample, so the refit still predicts the participants who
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
#' Fractional weighted bootstrap keeps every row in
#' the refit data with positive participant-level weights, so it is available for
#' individual `sops()` objects. The same holds for [comparisons()] results,
#' which also support `method = "mvn"`. For
#' FWB, the same participant weights used for
#' refitting are used for marginal or subgroup averaging. Stored-data
#' `sops()` draws and stored-data [comparisons()] draws expose the participant
#' weight as `fwb_weight`;
#' averaging each draw's comparisons with these weights reproduces the
#' [avg_comparisons()] draws. `avg_sops()` uses the weights internally and
#' returns already averaged draws.
#' Prediction data for such per-profile draw output must not already contain a
#' column named `fwb_weight`, because that name is reserved for bootstrap draw
#' weights.
#'
#' For marginal `avg_sops()` objects built from user-supplied `newdata`, the
#' supplied participants' starting states and covariates are treated as given.
#' This also applies to `sops(newdata = ...)`. FWB uses the
#' data stored on the fitted model for refit uncertainty, but does
#' not attach or apply draw weights to the supplied prediction profiles because
#' those rows cannot be assumed to align with the bootstrap participants.
#'
#' This holds even when `newdata` holds the very participants the model was
#' fitted to. Both calls below refit the model to resamples of the stored
#' data, so both reflect the uncertainty of the coefficients; they differ in
#' whom each draw predicts for:
#'
#' * `avg_sops(fit)` predicts, in each draw, the participants of that resample,
#'   so the draws also vary in which starting states and covariates are
#'   averaged over. Its intervals match unconditional variance.
#' * `avg_sops(fit, newdata = profiles)` predicts the same profiles in every
#'   draw, so their starting states and covariates are held fixed. Its
#'   intervals match conditional variance and are narrower.
#'
#' In one simulated trial (200 participants, 400 draws) with `newdata` set to the
#' fitted participants' own starting rows, the standard errors with `newdata` were
#' a median of 0.82 times those without it, and 0.23 times for an early visit
#' whose probability depends mostly on the starting state. Leave out `newdata`
#' to include the variation between participants; supply it to describe fixed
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
#' `variables = list(yprev = c("1", "2"))`, every participant starts in the set
#' state in each scenario. The same holds for a second-order model when
#' `variables` sets the state two visits back (the `p2_var` column, for
#' example `variables = list(ypprev = c("1", "2"))`). Real-time summaries then start from that state
#' rather than from the participants' observed starting states. Such results
#' support only conditional variance: use `method = "delta"` with
#' `vcov = "conditional"` (or a coefficient covariance matrix), or
#' `method = "mvn"`. Unconditional delta inference and the bootstrap and FWB
#' methods error, because they also account for which
#' participants were sampled, and that calculation is not supported once the
#' starting state is set. [state_time()] and [comparisons()] results are not
#' averaged over
#' participants, so with a set starting state they keep the conditional delta,
#' MVN, and FWB methods.
#'
#' @seealso [avg_sops()], [sops()], [get_draws()] to extract individual draws
#'   from any inference method.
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
#' # Average effect of treatment on the expected days outside hospital over
#' # days 1 to 14 (point estimates only with ci = FALSE before choosing an
#' # inference method explicitly)
#' days_home <- avg_comparisons(
#'   fit,
#'   variables = list(tx = c(0, 1)),
#'   estimand = "time_in_state",
#'   state_sets = list(home = c("1", "2")),
#'   times = 1:14,
#'   ci = FALSE
#' )
#'
#' # 20 draws of the coefficients from their multivariate normal distribution
#' # (leave n_draws = NULL for the default 4096 draws in an analysis)
#' inferences(days_home, method = "mvn", n_draws = 20, seed = 1)
#'
#' # Delta method with unconditional variance (the default for averages):
#' # accounts for the estimated coefficients and for which participants were
#' # sampled
#' inferences(days_home, method = "delta")
#'
#' # Conditional variance treats the participants' starting states and
#' # treatments as given, so its interval is usually narrower
#' inferences(days_home, method = "delta", vcov = "conditional")
#'
#' \donttest{
#' # Fractional weighted bootstrap: refits the model 10 times with random
#' # weights for the participants
#' inferences(days_home, method = "fwb", n_draws = 10, seed = 1)
#' }
#'
#' @export
inferences <- function(
  x,
  method = "mvn",
  n_draws = NULL,
  vcov = NULL,
  cluster = NULL,
  workers = NULL,
  seed = NULL,
  conf_level = 0.95,
  conf_type = "auto",
  null = "auto",
  return_draws = FALSE,
  use_coefstart = FALSE
) {
  # Force `x` before `with_local_seed()` so nested calls like
  # `inferences(avg_sops(fit, ...), seed = 1)` do not evaluate `x` inside the
  # inference seed scope and shift the RNG stream.
  force(x)
  method <- match.arg(method, choices = inferences_public_methods())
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

# Internal shorthand for analytical delta-method inference.
inferences_delta <- function(
  x,
  vcov = NULL,
  cluster = NULL,
  conf_level = 0.95,
  null = "auto",
  conf_type = "auto"
) {
  inferences_internal(
    x = x,
    method = "delta",
    vcov = vcov,
    cluster = cluster,
    conf_level = conf_level,
    conf_type = conf_type,
    null = null,
    return_draws = FALSE
  )
}

# Internal entry point to every inference method. Package code that runs
# inference on an intermediate result (for example, the SOPs behind an
# average time) calls this so that the method of the outer call is kept.
inferences_internal <- function(
  x,
  method = "mvn",
  n_draws = NULL,
  vcov = NULL,
  cluster = NULL,
  workers = NULL,
  seed = NULL,
  conf_level = 0.95,
  conf_type = "auto",
  null = "auto",
  return_draws = FALSE,
  use_coefstart = FALSE,
  skip_replay_check = FALSE
) {
  force(x)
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
      use_coefstart = use_coefstart,
      skip_replay_check = skip_replay_check
    )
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
  use_coefstart,
  skip_replay_check = FALSE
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
      if (is_borm_model(attr(x, "model"))) {
        paste0(
          " For a `borm` model, the SOPs already carry posterior intervals, ",
          "and `interpolate_sops()` recomputes them from the stored ",
          "posterior draws."
        )
      }
    )
  }

  if (!is.logical(return_draws) || length(return_draws) != 1L || is.na(return_draws)) {
    mostr_abort("`return_draws` must be `TRUE` or `FALSE`.")
  }
  conf_level <- validate_conf_level(conf_level)
  null_requested <- !is.null(null) && !identical(null, "auto")
  null <- resolve_inference_null(null, x)
  method <- match.arg(
    method,
    choices = c("mvn", "delta", "bootstrap", "fwb")
  )
  check_use_coefstart(use_coefstart, attr(x, "model"), method)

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
  # every method below starts from the estimates. `borm` results are left as
  # they are: their intervals and draws come from the posterior.
  if (!is_borm_model(attr(x, "model"))) {
    x <- clear_inference_results(x)
  }

  if (identical(method, "delta")) {
    if (is_borm_model(attr(x, "model"))) {
      mostr_abort(
        "Analytical delta inference is not available for `borm` models; ",
        "use the posterior intervals returned by `sops()`, `avg_sops()`, ",
        "`avg_comparisons()`, or `avg_state_time()`."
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

  if (is_borm_model(attr(x, "model"))) {
    if (null_requested) {
      warning(
        "Wald null tests are not computed for Bayesian posterior outputs.",
        call. = FALSE
      )
    }
    return(x)
  }

  # Every draw-based method (mvn, bootstrap, fwb) passes here; the delta
  # method and `borm` results returned above and never use `n_draws`.
  # `NULL` resolves to `mostr_const("mvn_default_n_draws")` (4096L) for
  # `method = "mvn"` and `mostr_const("bootstrap_default_n_draws")` (1000L)
  # for `"bootstrap"` and `"fwb"`.
  n_draws <- validate_n_draws(
    n_draws,
    min = 2L,
    default = if (identical(method, "mvn")) {
      mostr_const("mvn_default_n_draws")
    } else {
      mostr_const("bootstrap_default_n_draws")
    }
  )

  # Short-circuit unused comparison variables before running MVN simulation
  # draws: setting a variable absent from the fitted model cannot change any
  # prediction, so uncertainty columns are `NA` by construction.
  if (identical(method, "mvn") && comparison_variable_unused(x)) {
    if (!is.null(vcov)) {
      prepare_mvn_pca_plan(attr(x, "model"), vcov = vcov)
    }
    result <- x
    result$conf.low <- rep(NA_real_, nrow(result))
    result$conf.high <- rep(NA_real_, nrow(result))
    result$std.error <- rep(NA_real_, nrow(result))
    result <- restore_sops_attrs(result, x)
    attr(result, "method") <- "mvn"
    attr(result, "n_draws") <- 0L
    attr(result, "n_successful") <- 0L
    attr(result, "n_crossed_draws") <- 0L
    attr(result, "conf_level") <- conf_level
    attr(result, "conf_type") <- conf_type
    attr(result, "draws") <- NULL
    result <- order_estimate_columns(result)
    class(result) <- c(class(x)[1L], "data.frame")
    return(drop_unused_comparison_uncertainty(
      add_null_test(result, null, warn = null_requested)
    ))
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
      use_coefstart = use_coefstart,
      skip_replay_check = skip_replay_check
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
      return_draws = return_draws,
      from_inferences = !isTRUE(skip_replay_check)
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

  primary_class <- class(result)[1]
  attr(result, "method") <- method
  attr(result, "n_draws") <- attr(result, "n_draws") %||% n_draws
  attr(result, "conf_level") <- conf_level
  attr(result, "conf_type") <- conf_type
  if (!isTRUE(return_draws)) {
    attr(result, "draws") <- NULL
  }
  result <- order_estimate_columns(result)
  class(result) <- c(primary_class, "data.frame")
  drop_unused_comparison_uncertainty(
    add_null_test(result, null, warn = null_requested)
  )
}

# `"auto"` tests comparisons against "no effect": 0 for differences, 1 for
# ratios. Other objects have no natural null, so `"auto"` skips the test.
resolve_inference_null <- function(null, x) {
  comparison <- if (
    inherits(x, c("markov_avg_comparisons", "markov_comparisons"))
  ) {
    attr(x, "comparison_args")$comparison %||%
      unique(as.character(x$comparison))
  }
  validate_inference_null_value(null, comparison = comparison)
  if (identical(null, "auto")) {
    return(switch(
      comparison %||% "none",
      difference = 0,
      ratio = 1,
      NULL
    ))
  }
  null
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
  return_draws,
  from_inferences = TRUE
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

  if (is_avg) {
    group_cols <- c("time", "state", names(variables))
    if (!is.null(by)) {
      group_cols <- unique(c(group_cols, by))
    }
  } else {
    group_cols <- c("rowid", "time", "state")
  }
  object_keys <- sop_draw_cell_key(object, group_cols)

  # --- 3. Build Per-Batch Track 2 Evaluator & Run RQMC MVN Draws ---
  if (is_avg) {
    cell_index_cache <- NULL
    eval_batch <- make_avg_sops_mvn_batch_evaluator(
      model = model,
      newdata_pred = newdata_pred,
      grid = grid,
      variables = variables,
      by = by,
      times = times,
      settings = settings,
      workers = workers,
      reduce_batch_fn = function(avg_res) {
        if (is.null(cell_index_cache)) {
          cells <- posterior_group_cells(
            avg_res$group_setup$metadata,
            avg_res$times,
            y_levels
          )
          idx <- match(object_keys, sop_draw_cell_key(cells, group_cols))
          if (anyNA(idx)) {
            mostr_abort(
              "A simulation draw did not return every requested SOP cell."
            )
          }
          cell_index_cache <<- idx
        }
        if (identical(cell_index_cache, seq_len(ncol(avg_res$draw_values)))) {
          avg_res$draw_values
        } else {
          avg_res$draw_values[, cell_index_cache, drop = FALSE]
        }
      }
    )
    mvn_res <- run_mvn_rqmc_draws(
      model = model,
      n_draws = n_draws,
      vcov = vcov,
      conf_level = conf_level,
      conf_type = conf_type,
      point_estimates = object$estimate,
      eval_batch_fn = eval_batch,
      n_cells = nrow(object),
      workers = workers,
      max_draw_cells = NULL,
      keep_draws = isTRUE(return_draws),
      from_inferences = from_inferences
    )
    summary_stats <- mvn_res$summary
    draw_values_out <- mvn_res$draw_values
  } else {
    # Enforce `mostr.max_sops_draw_cells` on the full returned draw table size
    # before evaluating deduplicated profiles when `return_draws = TRUE`.
    if (isTRUE(return_draws)) {
      check_mvn_draw_cells(
        n_draws_needed = as.double(n_draws),
        n_cells = nrow(object),
        max_draw_cells = mostr_option("max_sops_draw_cells"),
        from_inferences = from_inferences
      )
    }
    prediction_data <- newdata_pred
    n_pat_pred <- nrow(newdata_pred)
    n_times_pred <- length(times)
    n_states_pred <- length(y_levels)
    n_tk <- n_times_pred * n_states_pred
    rowids <- if ("rowid" %in% names(newdata_pred)) {
      newdata_pred$rowid
    } else {
      seq_len(n_pat_pred)
    }
    cells <- data.frame(
      rowid = rep(rowids, times = n_tk),
      time = rep(rep(times, each = n_pat_pred), times = n_states_pred),
      state = rep(y_levels, each = n_pat_pred * n_times_pred),
      stringsAsFactors = FALSE
    )
    cell_index <- match(object_keys, sop_draw_cell_key(cells, group_cols))
    if (anyNA(cell_index)) {
      mostr_abort("A simulation draw did not return every requested SOP cell.")
    }

    # Deduplicate identical prediction profiles and route both
    # `return_draws = FALSE` and `return_draws = TRUE` through the single
    # profile-chunked runner (`mostr.posterior_working_bytes`).
    dp <- dedup_profile_rows(
      model = model,
      data = prediction_data,
      settings = settings
    )
    first_idx <- dp$first_idx
    prof_map <- dp$map
    newdata_u <- dp$data_u
    n_u <- dp$n_u
    stop_absorbing_start(newdata_u, settings, source = "rows")
    newdata_u <- prepare_prediction_rows(model, newdata_u, settings)

    pat_r <- ((cell_index - 1L) %% n_pat_pred) + 1L
    tk_r <- (cell_index - 1L) %/% n_pat_pred
    u_flat_r <- prof_map[pat_r] + tk_r * n_u

    rep_flat_u <- rep(first_idx, times = n_tk) +
      rep((seq_len(n_tk) - 1L) * n_pat_pred, each = n_u)
    idx_u <- match(rep_flat_u, cell_index)
    point_estimates_u <- ifelse(is.na(idx_u), NA_real_, object$estimate[idx_u])

    profile_chunks <- build_profile_draw_chunks(
      n_profiles = n_u,
      cells_per_profile = n_tk,
      n_draws = n_draws
    )
    cell_indices_by_chunk <- lapply(profile_chunks, function(u_idx) {
      rep(u_idx, times = n_tk) +
        rep((seq_len(n_tk) - 1L) * n_u, each = length(u_idx))
    })
    chunk_data <- lapply(profile_chunks, function(u_idx) {
      newdata_u[u_idx, , drop = FALSE]
    })
    reshape_in_place <- function(arr, ids, pos) {
      n_d <- dim(arr)[1L]
      dim(arr) <- c(n_d, length(arr) %/% n_d)
      arr
    }
    eval_chunk_batch <- function(chunk_idx, beta_batch) {
      n_cols_chunk <- length(cell_indices_by_chunk[[chunk_idx]])
      draw_res <- predict_markov_sops_draws(
        model = model,
        newdata = chunk_data[[chunk_idx]],
        times = times,
        settings = settings,
        beta_draws = beta_batch,
        workers = workers,
        rows_prepared = TRUE,
        chunk_reducer = reshape_in_place,
        drop_crossed = TRUE
      )
      unpack_mvn_draw_chunks(draw_res, nrow(beta_batch), n_cols_chunk)
    }
    mvn_res <- run_mvn_chunked_profile_draws(
      model = model,
      n_draws = n_draws,
      vcov = vcov,
      conf_level = conf_level,
      conf_type = conf_type,
      profile_chunks = profile_chunks,
      cell_indices_by_chunk = cell_indices_by_chunk,
      point_estimates = point_estimates_u,
      eval_chunk_batch_fn = eval_chunk_batch,
      workers = workers,
      keep_draws = isTRUE(return_draws),
      max_draw_cells = if (isTRUE(return_draws)) {
        mostr_option("max_sops_draw_cells")
      } else {
        NULL
      },
      from_inferences = from_inferences
    )
    summary_stats <- mvn_res$summary[u_flat_r, , drop = FALSE]
    rownames(summary_stats) <- NULL
    draw_values_out <- if (isTRUE(return_draws)) {
      mvn_res$draw_values[, u_flat_r, drop = FALSE]
    } else {
      NULL
    }
  }

  # --- 4. Attach Summaries by the Already-Known Cell Order ---
  final_result <- object
  final_result$conf.low <- summary_stats$conf.low
  final_result$conf.high <- summary_stats$conf.high
  final_result$std.error <- summary_stats$std.error

  final_result <- restore_sops_attrs(final_result, object)
  final_result <- attach_mvn_result_attrs(
    final_result,
    mvn_res,
    conf_level = conf_level,
    conf_type = conf_type
  )

  if (isTRUE(return_draws)) {
    attr(final_result, "draws") <- sop_draw_matrix_to_df(
      draw_values_out,
      object,
      mvn_res$draw_ids
    )
  }

  final_result
}

# Build a per-batch MVN evaluator for averaged SOP outputs (`avg_sops()`,
# `avg_state_time()`, and linear `avg_comparisons()`). `reduce_batch_fn(avg_res)`
# maps `predict_avg_sops_draws_matrix()` output to a `[nrow(beta_batch) x n_cells]`
# numeric matrix aligned with the target object's rows.
make_avg_sops_mvn_batch_evaluator <- function(
  model,
  newdata_pred,
  grid,
  variables,
  by,
  times,
  settings,
  workers,
  reduce_batch_fn
) {
  function(beta_batch) {
    avg_res <- predict_avg_sops_draws_matrix(
      model = model,
      newdata_expanded = newdata_pred,
      grid = grid,
      variables = variables,
      by = by,
      times = times,
      settings = settings,
      beta_draws = beta_batch,
      workers = workers,
      drop_crossed = TRUE
    )
    list(
      draw_values = reduce_batch_fn(avg_res),
      crossed = avg_res$crossed_draws,
      failed = avg_res$failed_draws
    )
  }
}

# Convert valid rows `ok_idx` of a `predict_avg_sops_draws_matrix()` batch into
# a tidy SOP draw data frame with sequential `draw_id = seq_along(ok_idx)`.
tidy_avg_sops_batch_draws <- function(avg_res, ok_idx) {
  cells <- posterior_group_cells(
    avg_res$group_setup$metadata,
    avg_res$times,
    avg_res$y_levels
  )
  posterior_draw_matrix_to_df(
    avg_res$draw_values[ok_idx, , drop = FALSE],
    cells,
    seq_along(ok_idx)
  )
}

# Pack a tidy reduced draw batch (with `draw_id` indexing `ok_idx`) into a
# `[n_batch x length(object_keys)]` numeric matrix aligned with `object_keys`.
pack_tidy_draw_matrix <- function(
  reduced,
  object_keys,
  key_cols,
  ok_idx,
  n_batch
) {
  n_cols <- length(object_keys)
  mat <- matrix(NA_real_, nrow = n_batch, ncol = n_cols)
  if (length(ok_idx) == 0L) {
    return(mat)
  }
  row_key <- do.call(
    paste,
    c(lapply(reduced[, key_cols, drop = FALSE], as.character), sep = "\r")
  )
  col_idx <- match(row_key, object_keys)
  draw_pos <- as.integer(reduced$draw_id)
  if (
    anyNA(col_idx) ||
      anyNA(draw_pos) ||
      nrow(reduced) != length(ok_idx) * n_cols
  ) {
    mostr_abort("A simulation draw did not return every requested cell.")
  }
  mat[cbind(ok_idx[draw_pos], col_idx)] <- as.numeric(reduced$estimate)
  mat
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
  point_estimates,
  n_threads = mostr_resolve_threads(use_option = TRUE),
  warn_undefined = TRUE
) {
  conf_level <- validate_conf_level(conf_level)
  alpha <- 1 - conf_level
  is_perc <- identical(conf_type, "perc")
  if (
    !is_perc &&
      (is.null(point_estimates) || length(point_estimates) != ncol(draw_values))
  ) {
    mostr_abort(
      "`point_estimates` must match the number of draw columns for Wald intervals."
    )
  }
  critical <- abs(stats::qnorm(alpha / 2))
  stats <- summarize_draw_matrix_native(
    draw_values = draw_values,
    alpha = alpha,
    is_perc = is_perc,
    critical = critical,
    point_estimates = if (is_perc) numeric() else point_estimates,
    n_threads = n_threads,
    summary_mode = 0L
  )
  if (isTRUE(warn_undefined) && any(stats$n_nan > 0L)) {
    warn_undefined_draw_counts(
      stats$n_nan,
      rep.int(nrow(draw_values), ncol(draw_values))
    )
  }
  out <- data.frame(
    conf.low = as.numeric(stats$conf.low),
    conf.high = as.numeric(stats$conf.high),
    std.error = as.numeric(stats$std.error)
  )
  attr(out, "n_nan") <- stats$n_nan
  out
}

sop_draw_matrix_to_df <- function(draw_values, object, draw_ids) {
  metadata_cols <- setdiff(names(object), inference_columns())
  metadata <- as.data.frame(object)[, metadata_cols, drop = FALSE]
  n_cells <- nrow(metadata)
  n_draws <- length(draw_ids)
  n_out <- n_cells * n_draws
  idx <- rep.int(seq_len(n_cells), times = n_draws)
  # Column-wise replication avoids `[.data.frame` allocating unique character
  # rownames for large draw tables before discarding them.
  cols <- lapply(as.list(metadata), function(col) {
    if (!is.null(dim(col))) {
      col[idx, , drop = FALSE]
    } else {
      rep(col, times = n_draws)
    }
  })
  cols$estimate <- as.vector(t(draw_values))
  cols$draw_id <- rep(draw_ids, each = n_cells)
  structure(
    cols,
    class = "data.frame",
    row.names = .set_row_names(n_out)
  )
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
