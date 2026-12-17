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
#'   bootstrap iterations (for `"bootstrap"` and `"fwb"`). Default is 1000.
#'   Must be a single whole number of at least 2; `method = "delta"` does not
#'   use it. For `borm` SOP objects this
#'   argument is ignored; rerun `sops()`/`avg_sops()` with `n_draws` and `seed`
#'   to change posterior draws.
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
#' # distribution (the default method); use 1000 or more in an analysis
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
      if (is_borm_model(attr(x, "model"))) {
        paste0(
          " For a `borm` model, the SOPs already carry posterior intervals, ",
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
  # method and `borm` results returned above and never use `n_draws`. One draw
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

  primary_class <- class(result)[1]
  attr(result, "method") <- method
  attr(result, "n_draws") <- n_draws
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

  # --- 4. Chunked Track 2 multi-draw SOP prediction & reduction ---
  if (is_avg) {
    avg_res <- predict_avg_sops_draws_matrix(
      model = model,
      newdata_expanded = newdata_pred,
      grid = grid,
      variables = variables,
      by = by,
      times = times,
      settings = settings,
      beta_draws = beta_draws,
      workers = workers
    )
    successful_ids <- avg_res$draw_ids
    if (length(successful_ids) == 0L) {
      mostr_abort("All simulation draws failed.")
    }
    cells <- posterior_group_cells(
      avg_res$group_setup$metadata,
      avg_res$times,
      y_levels
    )
    cell_index <- match(object_keys, sop_draw_cell_key(cells, group_cols))
    if (anyNA(cell_index)) {
      mostr_abort("A simulation draw did not return every requested SOP cell.")
    }
    draw_values <- if (
      identical(cell_index, seq_len(ncol(avg_res$draw_values)))
    ) {
      avg_res$draw_values
    } else {
      avg_res$draw_values[, cell_index, drop = FALSE]
    }
  } else {
    prediction_data <- newdata_pred
    n_pat_pred <- nrow(newdata_pred)
    n_times_pred <- length(times)
    n_states_pred <- length(y_levels)
    rowids <- if ("rowid" %in% names(newdata_pred)) {
      newdata_pred$rowid
    } else {
      seq_len(n_pat_pred)
    }
    cells <- data.frame(
      rowid = rep(rowids, times = n_times_pred * n_states_pred),
      time = rep(rep(times, each = n_pat_pred), times = n_states_pred),
      state = rep(y_levels, each = n_pat_pred * n_times_pred),
      stringsAsFactors = FALSE
    )
    cell_index <- match(object_keys, sop_draw_cell_key(cells, group_cols))
    if (anyNA(cell_index)) {
      mostr_abort("A simulation draw did not return every requested SOP cell.")
    }
    chunk_reducer <- function(arr, ids, pos) {
      mat <- matrix(as.numeric(arr), nrow = dim(arr)[1L])
      mat[, cell_index, drop = FALSE]
    }

    # --- 5. Apply Across All Draws via Unified Track 2 Engine ---
    draw_res <- predict_markov_sops_draws(
      model = model,
      newdata = prediction_data,
      times = times,
      settings = settings,
      beta_draws = beta_draws,
      workers = workers,
      chunk_reducer = chunk_reducer
    )

    # --- 6. Combine fixed-order draw cells ---
    successful_ids <- draw_res$draw_ids
    if (length(successful_ids) == 0L) {
      mostr_abort("All simulation draws failed.")
    }

    draw_values <- do.call(rbind, draw_res$chunks)
  }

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
  attr(final_result, "n_successful") <- length(successful_ids)

  if (return_draws) {
    attr(final_result, "draws") <- sop_draw_matrix_to_df(
      draw_values,
      object,
      successful_ids
    )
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
  conf_level <- validate_conf_level(conf_level)
  alpha <- 1 - conf_level
  is_perc <- identical(conf_type, "perc")
  critical <- abs(stats::qnorm(alpha / 2))
  stats <- summarize_draw_matrix_native(
    draw_values = draw_values,
    alpha = alpha,
    is_perc = is_perc,
    critical = critical,
    point_estimates = if (is_perc) numeric() else point_estimates,
    summary_mode = 0L
  )
  if (any(stats$n_nan > 0L)) {
    warn_undefined_draw_counts(
      stats$n_nan,
      rep.int(nrow(draw_values), ncol(draw_values))
    )
  }
  data.frame(
    conf.low = as.numeric(stats$conf.low),
    conf.high = as.numeric(stats$conf.high),
    std.error = as.numeric(stats$std.error)
  )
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
