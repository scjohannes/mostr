# Fitting entry point for Markov ordinal state transition models.

#' Fit a Markov ordinal state transition model
#'
#' `mostm()` fits a model for the transitions between ordinal states, such as
#' daily health states of hospitalized participants, and stores the data that
#' [sops()], [avg_sops()], [state_time()], [avg_comparisons()], [inferences()],
#' and the plotting functions need. Each row of `data` is one transition: the
#' response is a participant's state at one visit, and the predictors usually
#' include the state at the previous visit (`yprev`), time, and treatment.
#'
#' The model is a cumulative logit (proportional odds) model. `engine`
#' chooses the package that fits it:
#'
#' * `"orm"` (the default) fits by maximum likelihood with [rms::orm()].
#'   For a partial proportional odds model, name the predictors whose effect
#'   differs between thresholds in a one-sided `yde` formula, such as
#'   `yde = ~time`, and give `ytrans` — either a self-contained function of the
#'   state labels returning one column or a matrix of basis columns across
#'   thresholds (for example `ytrans = function(y) as.numeric(y)`), or
#'   `ytrans = "all"` for a separate effect at every cut-point after the first.
#'   `yde` and `ytrans` must be given together.
#' * `"vglm"` fits by maximum likelihood with [VGAM::vglm()]. It also supports
#'   partial proportional odds models with custom constraint matrices, in which
#'   some predictors have a separate effect at each threshold between states:
#'   supply
#'   `family = VGAM::cumulative(reverse = TRUE, parallel = FALSE)` together with
#'   `constraints`, or name the terms with a separate effect at each threshold
#'   in a `parallel` formula, for example
#'   `parallel = FALSE ~ rms::rcs(time, 4)`. A spline term counts as one term
#'   there, as in [VGAM::vglm()]; to give single spline columns their own
#'   constraint matrix, name them in `constraints` by their column names,
#'   which are the coefficient names without the `:1`, `:2`, ... threshold
#'   suffix, such as `"rms::rcs(time, 4)time'"`. Then give every column of
#'   that spline its matrix there and use `parallel = FALSE` or a formula that
#'   does not name the spline; `mostm()` refuses a `parallel` formula that
#'   names it.
#'   Without `family`, this engine fits the same proportional
#'   odds model as `"orm"`, so changing `engine` is enough to compare the two.
#' * `"borm"` fits a Bayesian model with `rmsb::borm()` (requiring `rmsb`
#'   version 2.0-0 or newer), which samples from the posterior distribution
#'   with Stan. Only the cumulative-logit link (`family = "logistic"`, the
#'   default) is supported. For a partial proportional odds model, supply
#'   `yde` and `ytrans` together, using the same syntax as `"orm"`: a
#'   self-contained function returning a single column or multiple basis
#'   columns across thresholds, or `ytrans = "all"` for a separate effect at
#'   every cut-point after the first. `method = "optimizing"` is not supported,
#'   because state occupancy probabilities require posterior draws.
#'
#' In a partial proportional odds model the thresholds (cut-points) between
#' states move with the predictors that have a separate effect at each
#' threshold, so for some covariate values, often outside the range of the
#' data, two thresholds can cross. The model then gives a negative probability
#' for a state, and state occupancy probabilities aren't defined. [sops()],
#' [avg_sops()], [state_time()], [comparisons()] and the other functions that
#' use the fit stop with an error that says for how many profiles and at which
#' time this happens; for `"borm"` fits it also says in how many posterior
#' draws, and [inferences()] says in how many simulation draws or bootstrap
#' samples. They never set the negative probability to zero. Check the
#' covariate values of those profiles, or simplify the terms with a separate
#' effect at each threshold. A negative value between \eqn{-10^{-10}} and zero
#' comes from rounding, not from crossed thresholds, and is set to zero.
#'
#' @param formula A model formula with the current state as the response, for
#'   example `ordered(y) ~ yprev + rms::rcs(time, 4) + tx`. Offsets and
#'   censored responses (`Ocens()`) are not supported. For the `"orm"` and
#'   `"borm"` engines, categorical predictors, including time, must be factor
#'   or character columns of `data` rather than converted with `factor()`
#'   inside the formula; for factor time, also set `first_followup_time`.
#'   Random-effect terms are available only for the `"borm"` engine via bare
#'   `cluster()`; see "Random effects" below. Stratification terms, `strat(g)`
#'   or `rms::strat(g)`, are errors for every engine: they give each stratum
#'   its own baseline hazard in a Cox model fitted with [rms::cph()] and have
#'   no meaning for an ordinal model. Enter `g` as an ordinary covariate
#'   instead; to let its effect differ between the thresholds between states,
#'   use partial proportional odds (`yde`/`ytrans` with `"orm"` or `"borm"`,
#'   or `parallel` with `"vglm"`).
#'
#'   Time terms are written inline, for example `rms::rcs(time, 4)`,
#'   `log(time)` or `rms::pol(time, 2)`; the prediction functions evaluate
#'   them at each requested time. For the `"orm"` and `"borm"` engines, use
#'   `rms::rcs()` and `rms::pol()` rather than `splines::ns()`,
#'   `splines::bs()` or `stats::poly()`, for time and for any other variable:
#'   rms evaluates the latter again on the prediction rows, which gives a
#'   different basis, so `mostm()` refuses them. For `"orm"` and `"borm"`,
#'   both rules apply to the `yde` formula as well.
#' @param data A data frame with one row per participant and visit.
#' @param ... Arguments for the engine, given by name. Each must be an
#'   argument of the chosen engine; an argument that belongs to a different
#'   engine is an error that names the engine it belongs to.
#'   * `"orm"`: arguments of [rms::orm()] and [rms::orm.fit()], such as
#'     `yde`, `ytrans`, `penalty`, `maxit`, or `na.action`.
#'   * `"vglm"`: arguments of [VGAM::vglm()], such as `family`, `constraints`,
#'     `coefstart`, or `control`, and of [VGAM::vglm.control()], such as
#'     `maxit` or `trace`. `family` defaults to
#'     `VGAM::cumulative(reverse = TRUE, parallel = TRUE)`. `xij` and `form2`
#'     are not accepted, neither directly nor inside `control`: VGAM uses them
#'     to give a predictor a different value at each threshold between states,
#'     but the state occupancy probabilities use one value of each predictor
#'     at every threshold.
#'   * `"borm"`: arguments of `rmsb::borm()`, such as `yde` and `ytrans` (which
#'     must be given together; see the description above), `iter`,
#'     `warmup`, `chains`, the prior settings `conc`, `psigma`, and `tausd`, or
#'     `backend` (for example `"rstan"` or `"cmdstan"`). Settings of the Stan sampler
#'     that `rmsb::borm()` has no argument for go in `sampling.args`: for
#'     example, `sampling.args = list(seed = 123)` makes the posterior draws
#'     reproducible, and `cores = 4` in the same list runs four chains in
#'     parallel. Without `cores` or `options(mc.cores = ...)`, the chains run
#'     one after another. Other arguments are passed on by `rmsb::borm()` to
#'     the Stan optimizer only, which finds the posterior mode before sampling,
#'     so a `seed` given directly to `mostm()` does not make the draws
#'     reproducible.
#'
#'   The design matrix and response are always kept on the fit, because the
#'   state occupancy and inference functions need them, so the engine
#'   arguments that control this (`x` and `y` for rms and rmsb, `x.arg` and
#'   `y.arg` for VGAM) are not accepted.
#' @param engine The package that fits the model: `"orm"`, `"vglm"`, or
#'   `"borm"`. See the description above.
#' @param id_var Name of the column in `data` that identifies participants, for
#'   example `"id"`. It is required, because the rows of one participant belong
#'   together: `mostm()` uses it to store each participant's starting row for
#'   automatic predictions, the `"orm"` and `"vglm"` engines use it for
#'   standard errors that allow for correlation between the transitions of one
#'   participant, and the bootstrap resamples or reweights whole participants by it.
#' @param time_var Name of the time column in `data`. It is used to find each
#'   participant's starting row, and [sops()] and the other prediction functions
#'   set this column to each requested visit.
#' @param p_var Name of the column in `data` that holds each participant's state at
#'   the previous visit, `"yprev"` by default. Like a supplied name, the
#'   default must be a column of `data`. The prediction functions replace
#'   it with each possible previous state as they move from visit to visit.
#' @param p2_var For a second-order model, the name of the column that holds
#'   each participant's state two visits back, for example `"ypprev"`. `NULL` (the
#'   default) fits a first-order model, in which the next state depends only on
#'   the previous one. The prediction functions take it from the fit, as they
#'   do `id_var`, `time_var` and `p_var`, and then use second-order
#'   calculations. Without it, a column with the older state in the formula
#'   would be held at each participant's starting value.
#' @param absorb The absorbing states, such as death: states that a participant
#'   never leaves, given as state labels, for example `absorb = "8"` or
#'   `absorb = c("home", "dead")`. The prediction functions keep a participant who
#'   reaches one of them there, and they never predict a transition out of
#'   it. `NULL` (the default) means that no state is absorbing. See
#'   "Absorbing states" below.
#' @param gap_var Name of the column that holds the time since each
#'   participant's previous visit, if the model includes it, for example `"gap"`.
#'   The prediction functions set this column to the difference between
#'   consecutive requested times, so the visits in `times` may be spaced
#'   unevenly. Time must be numeric. See "Time since the previous visit"
#'   below.
#' @param first_followup_time Time of the first visit after baseline. Each
#'   participant's row at this time is their starting row for automatic
#'   predictions. For numeric time, `NULL` (the default) uses 1, time may not
#'   be below 1, and a value you supply must be the earliest time in the data.
#'   Factor and character time need an explicit value, such as `"day 1"`.
#' @param weights Optional non-negative row weights: a column of `data` or a
#'   vector with one value per row of `data`. `engine = "vglm"` needs
#'   positive weights on the rows it fits. Not available for
#'   `engine = "borm"`. The weights are used only to fit the model:
#'   [avg_sops()], [avg_state_time()], and [avg_comparisons()] give every
#'   profile the same weight, and [inferences()] offers only conditional
#'   variance for a weighted fit.
#' @param subset Optional selection of the rows of `data` to fit, as a logical
#'   expression evaluated in `data`, for example `time <= 28`.
#' @param type Small-sample correction of the participant-clustered standard
#'   errors of the `"orm"` and `"vglm"` engines. `"HC0"` (the default) applies
#'   none. `"HC1"` multiplies the variance by \eqn{(m - 1) / (m - p)}, where
#'   \eqn{m} is the number of fitted rows with positive weight and \eqn{p} is
#'   the number of model coefficients.
#' @param cadjust Logical. Multiply the participant-clustered variance of the
#'   `"orm"` and `"vglm"` engines by \eqn{n / (n - 1)}, where \eqn{n} is the
#'   number of participants? `NULL` (the default) applies this correction. It is
#'   independent of `type`, so `type = "HC1"` with `cadjust = TRUE` applies
#'   both factors.
#'
#' @details
#' ## Starting rows
#'
#' Functions such as [sops()] and [avg_sops()] predict, by default, from each
#' fitted participant's row at `first_followup_time`. `mostm()` keeps these rows
#' before rows with a missing response are dropped, so a participant whose first
#' outcome is missing still has a starting row, as long as the participant has at
#' least one fitted transition. The starting row needs the participant ID, every
#' predictor of the model, the time, and the previous state; the response may
#' be missing. A fitted participant without a complete starting row is an error
#' when predictions are made: a later row is never used instead. Participants
#' without any fitted transition are not part of the fitted cohort.
#'
#' ## Participants left out of the fit
#'
#' The engine drops every row with a missing value in a model variable (the
#' response, the previous state, or a predictor). A participant who loses only
#' some rows stays in the fit. A participant who loses every row is not part of
#' the fit, and `mostm()` warns and names them (a warning of class
#' `mostr_warning_dropped_participants`, whose `ids` field holds all their IDs).
#' These participants are left out of predictions from the stored starting rows
#' and out of the participants that bootstrap and fractional weighted bootstrap
#' resample in [inferences()], so every draw standardises over the same
#' participants as the estimate. Participants whose rows are all excluded by `subset`
#' are not named: you left them out on purpose.
#'
#' ## Absorbing states
#'
#' A participant who reaches an absorbing state, such as death, stays there. The
#' data therefore contain transitions into it but none out of it, and the
#' model can't say what happens after it. Name such states in `absorb`: the
#' prediction functions then keep the probability of being in them, and
#' predict transitions only from the other states. `mostm()` never works out
#' the absorbing states from the data, because a state that is seen only as
#' an outcome, at a participant's last visit, need not be absorbing.
#'
#' `mostm()` checks `absorb` against the fitted rows of `data`:
#'
#' * Each label must be a state of the response.
#' * No fitted row may have an absorbing state as its previous state
#'   (`p_var`) or, for a second-order model, as the state two visits back
#'   (`p2_var`): a participant in an absorbing state has no further transitions.
#'   Remove such rows first; [prepare_markov_data()] does this for the
#'   previous state.
#' * A state that occurs as an outcome but never as a previous state, and is
#'   not named in `absorb`, gives a warning: it may be absorbing. Without
#'   `absorb`, a model with a numeric previous state, such as
#'   `rms::rcs(yprev, 4)`, predicts transitions out of such a state from the
#'   other states' transitions, so dead participants can come back to life. With
#'   a factor previous state, the prediction functions stop instead, because
#'   the model has no coefficient for that previous state.
#'
#' Bootstrap refits keep the absorbing states of the fit. A resample in which
#' no participant reaches one of them has no transitions into it, so its refit
#' leaves that state out, and the state's probability is 0 in that resample.
#'
#' ## Time since the previous visit
#'
#' When visits are spaced unevenly, the model can include the time since each
#' participant's previous visit as a predictor, in a column named by `gap_var`.
#' The prediction functions then set that column for every transition: to the
#' difference between the requested time and the one before it, and, for the
#' first requested time, to that time itself, that is, the time since time 0.
#' So with numeric time and `times = c(1, 2, 4, 7)`, the gaps are 1, 1, 2 and
#' 3. A participant's first visit after baseline in the fitted data should
#' therefore have a gap equal to its time.
#'
#' `mostm()` checks that the gap column is numeric, that time is numeric, and
#' that on every row after a participant's first the gap equals the time since
#' the participant's previous row, so that both columns use the same unit. Factor
#' or character time can't be used with `gap_var`, because visit labels don't
#' say how much time passes between visits.
#'
#' ## Weights and subsets
#'
#' `weights` and `subset` are evaluated once, first in `data` and then where
#' `mostm()` was called, so they can refer to vectors outside `data`. The
#' weights must be finite and non-negative. `engine = "orm"` fits a row with
#' zero weight as if it were left out; `engine = "vglm"` cannot fit such a
#' row, so leave it out with `subset`. The data stored on the fit contain
#' only the rows selected by `subset`, and each row keeps its weight, so
#' bootstrap refits resample rows together with their weights.
#'
#' ## Standard errors
#'
#' For the `"orm"` and `"vglm"` engines, the covariance matrix of the
#' coefficients stored on the fit gives standard errors that remain valid when
#' the transitions of one participant are correlated. It comes from a sandwich
#' estimator that adds up the contributions of each participant, as identified by
#' `id_var` (cluster-robust standard errors); `type` and `cadjust` set its
#' small-sample corrections. Use `vcov(fit)` (the default `type = "robust"`)
#' for this cluster-robust covariance, or `vcov(fit, type = "model")` for the
#' model-based covariance. The cluster-robust covariance is used by
#' `inferences(method = "mvn")`. For the `"borm"` engine, uncertainty comes
#' from the posterior draws.
#'
#' `mostm()` stops when this covariance cannot be computed, for example when
#' the fitting algorithm has not converged or some coefficients grow without
#' bound because a transition never occurs in the data. The `"orm"` and
#' `"borm"` engines also need the logit link (`family = "logistic"`, the
#' default), which the state occupancy functions require as well.
#'
#' ## Random effects
#'
#' A random effect is a shift on the log-odds scale that belongs to one participant
#' and applies at all of that participant's visits. It describes participants who do
#' better or worse throughout than their previous state and covariates predict.
#'
#' Only `engine = "borm"` supports random effects. For a random intercept for
#' each participant, add `cluster(id)` to the formula, where `id` is the column that
#' identifies participants, and attach rms and rmsb with `library()` so that
#' `cluster()` can be found. Write the term without a package prefix:
#' `rmsb::borm()` would fit `rms::cluster(id)` as an ordinary predictor, a
#' straight-line effect of the ID number, so `mostm()` stops with an error. To
#' include each participant's estimated random effect in predictions, use
#' `include_re = TRUE` in [sops()] or [avg_sops()]; see
#' [the Bayesian article](https://scjohannes.github.io/mostr/articles/bayesian-rmsb-sops.html).
#' With `cluster()` on another variable, such as `cluster(site)`, each value of
#' that variable has one random effect, and `include_re = TRUE` gives each
#' prediction row the random effect of its value of that variable.
#'
#' With `engine = "orm"` or `"vglm"`, `cluster()` and `mix_re()` terms are
#' errors, although [rms::orm()] can fit them from rms version 8.2 on. State
#' occupancy probabilities from such a fit would describe only a participant whose
#' random effect is 0, which is not the average over participants. With these
#' engines, the participant-clustered standard errors described under "Standard
#' errors" already allow for correlation between the transitions of one
#' participant. `mix_re()`, which lets the
#' size of the random effect differ between the first follow-up and later visits,
#' is not available for any engine.
#'
#' ## Refits
#'
#' Bootstrap inference (`inferences(method = "bootstrap")` and
#' `method = "fwb"`) refits the model to resampled participants by calling `mostm()`
#' again with the same engine and arguments. The refits use the argument values
#' from the original fit, so changing a variable after fitting does not change
#' the refits.
#'
#' The state occupancy, inference, and diagnostic functions accept only fits
#' made by `mostm()`; a model fitted directly with [rms::orm()],
#' [VGAM::vglm()], or `rmsb::borm()` lacks the stored data they need.
#'
#' @return An object of class `c("mostm_<engine>", "mostm")` (for example
#'   `c("mostm_orm", "mostm")`), with components:
#'   * `fit`: the underlying fitted engine object (`orm`, `vglm`, or `borm`).
#'   * `engine`: the engine name (`"orm"`, `"vglm"`, or `"borm"`).
#'   * `settings`: a `markov_settings` object holding column names, Markov
#'     order, state labels, absorbing states, and gap column.
#'   * `call`: the matched `mostm()` call.
#'   * `vcov`: a list with `robust` (the participant-clustered sandwich covariance
#'     matrix), `model` (the model-based covariance matrix), and `info`
#'     (sandwich metadata); all three are `NULL` for `"borm"` fits. For a
#'     penalized `"orm"` fit, `robust` is the sampling variance of the
#'     penalized estimates around the values they estimate and does not include
#'     shrinkage bias.
#'   * `data`: a list holding the fitted data, refit data, starting profiles,
#'     and refit metadata.
#'
#'   Standard methods [stats::coef()], [stats::vcov()], [print()], [summary()],
#'   [stats::logLik()], and [stats::formula()] work directly on `mostm` objects.
#'
#' @examples
#' # Daily states of 100 simulated participants over 10 days: 1 is the best state
#' # and 8 is death
#' trajectories <- sim_markov(
#'   "actt2",
#'   n = 100,
#'   times = 1:10,
#'   seed = 1
#' )
#' model_data <- prepare_markov_data(trajectories, absorb = 8)
#'
#' # State 8, death, is absorbing: participants who reach it stay there.
#' fit <- mostm(
#'   ordered(y) ~ yprev + rms::rcs(time, 3) + tx,
#'   data = model_data,
#'   id_var = "id",
#'   absorb = "8"
#' )
#'
#' # The same model fitted with VGAM
#' fit_vglm <- mostm(
#'   ordered(y) ~ yprev + rms::rcs(time, 3) + tx,
#'   data = model_data,
#'   id_var = "id",
#'   absorb = "8",
#'   engine = "vglm"
#' )
#' # Both engines reach the same maximum of the log-likelihood
#' c(orm = stats::logLik(fit), vglm = stats::logLik(fit_vglm))
#'
#' # Probability of each state on day 10 with and without treatment. SOPs are
#' # calculated one day at a time, so request every day up to day 10 (20 draws
#' # here for speed; leave n_draws = NULL for the default 4096 draws in an
#' # analysis).
#' sops_by_arm <- avg_sops(
#'   fit,
#'   variables = list(tx = c(0, 1)),
#'   times = 1:10,
#'   n_draws = 20,
#'   seed = 1
#' )
#' sops_by_arm[sops_by_arm$time == 10, ]
#'
#' \donttest{
#' if (requireNamespace("rmsb", quietly = TRUE) &&
#'   exists("borm", envir = asNamespace("rmsb"), inherits = FALSE)) {
#'   # A Bayesian model in which the effect of time differs between the state
#'   # thresholds (partial proportional odds), the kind of model that the
#'   # VIOLET preset simulates. Its states are 1 (home), 2 (hospital), 3
#'   # (ventilator or ARDS) and 4 (dead). `yde = ~time` lets the time effect
#'   # differ between thresholds, and `ytrans` sets how: here it grows linearly
#'   # with the state number of the threshold. Stan's sampling takes about a
#'   # minute.
#'   violet <- sim_markov("violet", n = 60, times = 1:10, seed = 1)
#'   violet_data <- prepare_markov_data(violet, absorb = 4)
#'   fit_borm <- mostm(
#'     ordered(y) ~ yprev + time + tx,
#'     data = violet_data,
#'     id_var = "id",
#'     absorb = "4",
#'     engine = "borm",
#'     yde = ~time,
#'     ytrans = function(y) as.numeric(y),
#'     iter = 1000,
#'     chains = 2,
#'     loo = FALSE,
#'     refresh = 0,
#'     sampling.args = list(seed = 1)
#'   )
#' }
#' }
#'
#' @seealso [sops()] and [avg_sops()] for state occupancy probabilities,
#'   [inferences()] for confidence intervals, and [prepare_markov_data()] for
#'   preparing the data.
#' @export
mostm <- function(
  formula,
  data,
  ...,
  engine = c("orm", "vglm", "borm"),
  id_var,
  time_var = "time",
  p_var = "yprev",
  p2_var = NULL,
  absorb = NULL,
  gap_var = NULL,
  first_followup_time = NULL,
  weights = NULL,
  subset = NULL,
  type = c("HC0", "HC1"),
  cadjust = NULL
) {
  model_call <- match.call()
  refit_args <- markov_capture_refit_args(
    model_call,
    environment(),
    names(formals(sys.function())),
    ...
  )
  if (identical(engine, "blrm")) {
    mostr_abort(
      "`engine = \"blrm\"` has been replaced by `engine = \"borm\"` ",
      "(which uses `rmsb::borm()` and supports `yde` and `ytrans`). ",
      "Use `mostm(..., engine = \"borm\")` instead."
    )
  }
  engine <- match.arg(engine)
  model_call[[1L]] <- quote(mostm)
  model_call$engine <- engine
  dots <- match.call(expand.dots = FALSE)$...

  if (engine == "borm") {
    if (!requireNamespace("rmsb", quietly = TRUE)) {
      mostr_abort(
        "Package 'rmsb' (>= 2.0-0) is required for `engine = \"borm\"`."
      )
    }
    if (!exists("borm", envir = asNamespace("rmsb"), inherits = FALSE)) {
      mostr_abort(
        "`engine = \"borm\"` requires `rmsb` version 2.0-0 or newer ",
        "(which provides `rmsb::borm()`). Upgrade the 'rmsb' package."
      )
    }
  }
  mostm_check_engine_args(engine, dots, refit_args)

  if (engine == "borm") {
    if (!missing(type) || !is.null(cadjust)) {
      mostr_abort(
        "`type` and `cadjust` set the participant-clustered standard errors of the ",
        "\"orm\" and \"vglm\" engines. `engine = \"borm\"` takes its ",
        "uncertainty from the posterior draws."
      )
    }
    if (!is.null(model_call$weights)) {
      mostr_abort(
        "`weights` is not available for `engine = \"borm\"`, because ",
        "`rmsb::borm()` does not accept row weights."
      )
    }
    borm_method <- refit_args[["method"]]
    if (!is.null(borm_method)) {
      resolved_method <- if (is.character(borm_method) && length(borm_method) == 1L) {
        tryCatch(
          match.arg(tolower(borm_method), c("both", "sampling", "optimizing")),
          error = function(e) tolower(borm_method)
        )
      } else {
        borm_method
      }
      if (identical(resolved_method, "optimizing")) {
        mostr_abort(
          "`method = \"optimizing\"` is not supported for `engine = \"borm\"`: ",
          "it computes only a posterior mode without posterior draws, so ",
          "`sops()` and other state occupancy functions cannot use it. ",
          "Use `method = \"both\"` (the default) or `method = \"sampling\"`."
        )
      }
    }
    borm_family <- refit_args[["family"]]
    if (
      !is.null(borm_family) &&
        (!is.character(borm_family) ||
          length(borm_family) != 1L ||
          !identical(tolower(borm_family), "logistic"))
    ) {
      stop_unsupported_markov_link(borm_family)
    }
  }
  type <- match.arg(type)
  if (missing(data) || !is.data.frame(data)) {
    mostr_abort("`data` must be supplied as a data frame.")
  }
  mostm_check_ocens(formula)
  if (terms_has_offset(stats::terms(formula, specials = "offset", data = data))) {
    stop_unsupported_offset()
  }
  if (engine %in% c("orm", "borm")) {
    mostm_check_inline_factors(formula, engine, time_var)
    mostm_check_data_dependent_bases(formula, engine)
  }
  mostm_check_random_effects(formula, engine)
  mostm_check_strata(formula, engine)

  yde_formula <- if (engine %in% c("orm", "borm")) {
    mostm_validate_yde_args(engine, refit_args, time_var, data)
  } else {
    NULL
  }

  if (missing(id_var) || is.null(id_var)) {
    mostr_abort(
      "`mostm()` needs `id_var`, the name of the column in `data` that ",
      "identifies participants, for example `id_var = \"id\"`. Standard errors that ",
      "allow for correlation between the transitions of one participant, the ",
      "stored starting row of each participant, and the bootstrap all need to know ",
      "which rows belong to the same participant."
    )
  }
  id_var <- validate_markov_id_var(id_var, data, "data")
  if (
    !is.character(time_var) ||
      length(time_var) != 1L ||
      is.na(time_var) ||
      !time_var %in% names(data)
  ) {
    mostr_abort(
      "The time column `",
      format(time_var),
      "` is not in `data`. Set `time_var` to the column that holds the ",
      "visit time; `mostm()` uses it to find each participant's starting row."
    )
  }
  validate_mostm_previous_state_vars(p_var, p2_var, data)
  # Bootstrap refits use only the coefficients, so they skip the duplicate
  # check, the starting rows, and the participant-clustered covariance.
  coefficients_only <- markov_refit_coefficients_only()
  if (!coefficients_only) {
    warn_duplicate_markov_id_time(data, id_var, time_var = time_var)
  }

  # Row weights and `subset` are evaluated once here, in the caller's frame,
  # so they may refer to variables that exist only there. The weights are
  # stored as a column of `data`, which keeps them aligned with resampled
  # rows during bootstrap refits.
  eval_env <- parent.frame()
  prior_weight_column <- NULL
  if (!is.null(model_call$weights)) {
    prior_weights <- markov_eval_prior_weights(
      model_call$weights,
      data,
      eval_env
    )
    if (!is.null(prior_weights)) {
      prior_weight_column <- markov_prior_weight_column()
      data[[prior_weight_column]] <- prior_weights
    }
  }
  subset_rows <- if (!is.null(model_call$subset)) {
    eval(model_call$subset, data, eval_env)
  }
  if (!coefficients_only && !is.null(subset_rows) && anyNA(subset_rows)) {
    n_na <- sum(is.na(subset_rows))
    rlang::warn(
      paste0(
        "`subset` evaluated to `NA` for ",
        n_na,
        if (n_na == 1L) " row; this row is" else " rows; these rows are",
        " excluded from the fit."
      ),
      class = "mostr_warning_subset_na"
    )
  }
  # VGAM::vglm() replaces a zero weight by a tiny positive one and then fails
  # in its log-likelihood; rms::orm() fits zero weights as dropped rows.
  if (engine == "vglm" && !is.null(prior_weight_column)) {
    fitted_rows <- mostm_subset_row_index(subset_rows, nrow(data))
    if (any(as.matrix(prior_weights)[fitted_rows, ] == 0)) {
      mostr_abort(
        "`VGAM::vglm()` cannot fit rows with zero weight. Leave those rows ",
        "out with `subset`, or use `engine = \"orm\"`, which fits them as ",
        "dropped rows."
      )
    }
  }

  # Bootstrap refits reuse the checked absorbing states and gap column; a
  # resample without a death would otherwise fail the check that `absorb`
  # names states of the response.
  if (!coefficients_only) {
    absorb <- validate_mostm_absorb(
      absorb,
      formula = formula,
      data = data,
      rows = mostm_subset_row_index(subset_rows, nrow(data)),
      p_var = p_var,
      p2_var = p2_var
    )
    validate_mostm_gap_var(gap_var, data, id_var, time_var)
  }

  setup <- list(
    formula = formula,
    data = data,
    dots = dots,
    subset_rows = subset_rows,
    prior_weight_column = prior_weight_column,
    eval_env = eval_env,
    data_name = if (is.language(model_call$data)) {
      as.character(model_call$data)
    } else {
      character()
    }
  )
  fitted <- engine_fit(engine, setup, ...)

  fit_data <- fitted$fit_data
  stored <- markov_prepare_stored_data(
    data = data,
    formula = formula,
    subset = subset_rows,
    fit_data = fit_data,
    id_var = id_var,
    time_var = time_var,
    first_followup_time = first_followup_time,
    starting_profiles = !coefficients_only,
    secondary_formula = if (
      engine %in% c("orm", "borm") && inherits(yde_formula, "formula")
    ) {
      yde_formula
    } else {
      NULL
    }
  )
  # Bootstrap refits store no starting profiles, so they find no dropped
  # participants and stay silent.
  if (length(stored$dropped_ids)) {
    warn_dropped_participants(stored$dropped_ids, id_var)
  }
  # The column names and model settings that every later call on the fit
  # reads, built once here. The engines record the states in fitted order
  # (VGAM as the response's column names, rms and rmsb as its levels); an
  # object without them can't be used to predict (`stop_no_fitted_states()`).
  y_levels <- markov_model_ylevels_or_null(fitted$fit)
  settings <- markov_settings(
    id_var = id_var,
    time_var = time_var,
    p_var = p_var,
    p2_var = p2_var,
    y_levels = y_levels,
    absorb = absorb,
    gap_var = gap_var,
    from_fit = setdiff(
      markov_settings_fit_fields(),
      if (is.null(y_levels)) "y_levels"
    )
  )
  raw_fit <- fitted$fit
  vcov_info <- list(robust = NULL, model = NULL, info = NULL)
  if (!coefficients_only && engine != "borm") {
    # The participant-clustered covariance of orm fits needs the logit link, which
    # every state occupancy function also requires.
    if (engine == "orm" && !identical(raw_fit$family, "logistic")) {
      stop_unsupported_markov_link(raw_fit$family)
    }
    vcov_info <- engine_robcov(
      engine = engine,
      fit = raw_fit,
      cluster = fit_data[[id_var]],
      type = type,
      cadjust = cadjust
    )
  }
  if (
    identical(engine, "borm") &&
      !isTRUE(refit_args$standata)
  ) {
    validate_markov_model_borm(raw_fit)
  }

  model <- new_mostm(
    fit = raw_fit,
    engine = engine,
    settings = settings,
    call = model_call,
    vcov = vcov_info,
    data = list(
      fit = fit_data,
      refit = stored$refit_data,
      starting_profiles = stored$starting_profile_data,
      starting_profile_metadata = stored$starting_profile_metadata,
      refit_args = refit_args,
      prior_weight_column = prior_weight_column
    )
  )
  validate_mostm(model)
  model
}

# Construct a `mostm` S3 object (Option A1 contract).
new_mostm <- function(
  fit,
  engine,
  settings,
  call,
  vcov = list(robust = NULL, model = NULL, info = NULL),
  data = list(
    fit = NULL,
    refit = NULL,
    starting_profiles = NULL,
    starting_profile_metadata = NULL,
    refit_args = NULL,
    prior_weight_column = NULL
  )
) {
  structure(
    list(
      fit = fit,
      engine = engine,
      settings = settings,
      call = call,
      vcov = vcov,
      data = data
    ),
    class = c(paste0("mostm_", engine), "mostm")
  )
}

# Single structural validator for `mostm` objects.
validate_mostm <- function(x) {
  if (!inherits(x, "mostm") || !is.list(x)) {
    if (inherits(x, "blrm")) {
      mostr_abort(
        "Model-based Markov workflows require fits created by `mostm()`, ",
        "and `rmsb::blrm()` has been replaced by `rmsb::borm()`. ",
        "Refit this model with `mostm(engine = \"borm\")`."
      )
    }
    expected_engine <- if (inherits(x, "borm")) {
      "borm"
    } else if (inherits(x, c("vglm", "robcov_vglm"))) {
      "vglm"
    } else if (inherits(x, "orm")) {
      "orm"
    } else {
      NULL
    }
    if (!is.null(expected_engine)) {
      mostr_abort(
        "Model-based Markov workflows require fits created by `mostm()`. ",
        "Refit this model with `mostm(engine = \"",
        expected_engine,
        "\")`."
      )
    }
    mostr_abort(
      "Expected a `mostm` object created by `mostm()`, got an object of ",
      "class `",
      paste(class(x), collapse = "/"),
      "`."
    )
  }

  engine <- x$engine
  if (
    !is.character(engine) ||
      length(engine) != 1L ||
      is.na(engine) ||
      !engine %in% markov_engines()
  ) {
    mostr_abort("`mostm` object has an invalid `engine` field.")
  }

  expected_subclass <- paste0("mostm_", engine)
  if (!inherits(x, expected_subclass)) {
    mostr_abort(
      "`mostm` object with `engine = \"",
      engine,
      "\"` must inherit from `",
      expected_subclass,
      "`."
    )
  }

  is_borm_standata <- identical(engine, "borm") &&
    is.list(x$fit) &&
    isTRUE(x$data$refit_args$standata)
  if (is.null(x$fit) || (!inherits(x$fit, engine) && !is_borm_standata)) {
    mostr_abort(
      "`mostm` object with `engine = \"",
      engine,
      "\"` must store a fitted `",
      engine,
      "` object in `$fit`."
    )
  }

  if (!inherits(x$settings, "markov_settings")) {
    mostr_abort(
      "`mostm` object must store a `markov_settings` object in `$settings`."
    )
  }

  if (
    !is.list(x$vcov) ||
      !all(c("robust", "model", "info") %in% names(x$vcov))
  ) {
    mostr_abort(
      "`mostm` object must store `robust`, `model`, and `info` entries in ",
      "`$vcov`."
    )
  }

  if (!is.list(x$data)) {
    mostr_abort("`mostm` object must store a list in `$data`.")
  }

  invisible(x)
}

#' Methods for `mostm` objects
#'
#' Standard S3 methods for Markov ordinal state transition models fitted by
#' [mostm()].
#'
#' @param object,x A `mostm` object returned by [mostm()].
#' @param type Character string for `vcov()`: `"robust"` (the default) returns
#'   the participant-clustered sandwich covariance matrix, and `"model"` returns
#'   the model-based covariance matrix. Not available for `engine = "borm"`,
#'   which represents uncertainty with posterior draws.
#' @param digits Minimum number of significant digits to print in
#'   `print.summary.mostm()`.
#' @param ... Additional arguments passed to the underlying engine method where
#'   supported.
#'
#' @return
#' * `coef()`: a named numeric vector of model coefficients.
#' * `vcov()`: a variance-covariance matrix of the model coefficients.
#' * `logLik()`: the log-likelihood of the fitted `"orm"` or `"vglm"` model.
#' * `formula()`: the model formula.
#' * `print()`: `x`, invisibly.
#' * `summary()`: an object of class `"summary.mostm"`.
#' * `print.summary.mostm()`: `x`, invisibly.
#'
#' @examples
#' # Daily states of 100 simulated participants over 10 days: 1 is the best state
#' # and 8 is death
#' trajectories <- sim_markov("actt2", n = 100, times = 1:10, seed = 1)
#' model_data <- prepare_markov_data(trajectories, absorb = 8)
#' fit <- mostm(
#'   ordered(y) ~ yprev + rms::rcs(time, 3) + tx,
#'   data = model_data,
#'   id_var = "id",
#'   absorb = "8"
#' )
#'
#' # Printing shows the engine, the Markov order and the coefficients
#' fit
#'
#' # Coefficients with participant-clustered robust standard errors
#' summary(fit)
#'
#' coef(fit)
#' logLik(fit)
#'
#' # Robust (the default) and model-based standard errors of the treatment effect
#' sqrt(diag(vcov(fit)))["tx"]
#' sqrt(diag(vcov(fit, type = "model")))["tx"]
#'
#' @name mostm-methods
#' @rdname mostm-methods
#' @importFrom stats coef vcov logLik formula
#' @export
coef.mostm <- function(object, ...) {
  validate_mostm(object)
  stats::coef(object$fit, ...)
}

#' @rdname mostm-methods
#' @export
vcov.mostm <- function(object, type = c("robust", "model"), ...) {
  validate_mostm(object)
  type <- match.arg(type)
  if (identical(object$engine, "borm")) {
    mostr_abort(
      "`vcov()` is not available for `engine = \"borm\"` fits: Bayesian ",
      "models represent uncertainty with posterior draws rather than a ",
      "frequentist covariance matrix."
    )
  }
  out <- if (identical(type, "robust")) {
    object$vcov$robust
  } else {
    object$vcov$model
  }
  if (is.null(out)) {
    mostr_abort(
      "This `mostm` object does not store a ",
      type,
      " variance-covariance matrix."
    )
  }
  out
}

#' @rdname mostm-methods
#' @export
logLik.mostm <- function(object, ...) {
  validate_mostm(object)
  if (identical(object$engine, "borm")) {
    mostr_abort(
      "`logLik()` is not available for `engine = \"borm\"` fits."
    )
  }
  stats::logLik(object$fit, ...)
}

#' @rdname mostm-methods
#' @export
formula.mostm <- function(x, ...) {
  validate_mostm(x)
  stats::formula(x$fit, ...)
}

mostm_engine_label <- function(engine) {
  switch(
    engine,
    orm = "orm (rms::orm)",
    vglm = "vglm (VGAM::vglm)",
    borm = "borm (rmsb::borm)",
    engine
  )
}

mostm_cluster_count <- function(object) {
  if (!is.null(object$vcov$info$n_clusters)) {
    return(object$vcov$info$n_clusters)
  }
  fit_data <- object$data$fit
  id_var <- object$settings$id_var
  if (
    is.data.frame(fit_data) &&
      !is.null(id_var) &&
      id_var %in% names(fit_data)
  ) {
    return(length(unique(fit_data[[id_var]])))
  }
  NA_integer_
}

mostm_obs_count <- function(object) {
  if (!is.null(object$vcov$info$n)) {
    return(object$vcov$info$n)
  }
  if (is.data.frame(object$data$fit)) {
    return(nrow(object$data$fit))
  }
  NA_integer_
}

print_mostm_header <- function(call, engine, settings, n_obs, n_clusters) {
  cat("Markov ordinal state transition model (mostm)\n")
  if (!is.null(call)) {
    cat("Call:\n")
    print(call)
    cat("\n")
  }

  cat("Engine: ", mostm_engine_label(engine), "\n", sep = "")
  order_label <- if (identical(settings$order, 2L)) {
    "2 (second-order)"
  } else {
    "1 (first-order)"
  }
  cat("Order:  ", order_label, "\n", sep = "")
  if (!is.null(settings$y_levels)) {
    cat(
      "States: ",
      paste(as_state_labels(settings$y_levels), collapse = ", "),
      "\n",
      sep = ""
    )
  }
  absorb_label <- if (length(settings$absorb)) {
    paste(as_state_labels(settings$absorb), collapse = ", ")
  } else {
    "none"
  }
  cat("Absorbing: ", absorb_label, "\n", sep = "")

  if (!is.na(n_obs)) {
    cluster_text <- if (!is.na(n_clusters)) {
      paste0(" (", n_clusters, " clusters by `", settings$id_var, "`)")
    } else {
      ""
    }
    cat("Observations: ", n_obs, cluster_text, "\n", sep = "")
  }
  invisible(NULL)
}

#' @rdname mostm-methods
#' @export
print.mostm <- function(x, ...) {
  validate_mostm(x)
  print_mostm_header(
    call = x$call,
    engine = x$engine,
    settings = x$settings,
    n_obs = mostm_obs_count(x),
    n_clusters = mostm_cluster_count(x)
  )
  if (identical(x$engine, "borm") && is.matrix(x$fit$draws)) {
    cat("Posterior draws: ", nrow(x$fit$draws), "\n", sep = "")
  } else if (!is.null(x$vcov$info)) {
    cat(
      "Variance: cluster-robust (",
      x$vcov$info$type,
      if (isTRUE(x$vcov$info$cadjust)) ", cadjust = TRUE" else ", cadjust = FALSE",
      ")\n",
      sep = ""
    )
  }

  coefs <- tryCatch(stats::coef(x), error = function(e) NULL)
  if (is.numeric(coefs) && length(coefs) > 0L) {
    cat("\nCoefficients:\n")
    if (!is.null(x$vcov$robust)) {
      se <- sqrt(pmax(diag(x$vcov$robust), 0))
      coef_display <- rbind(Estimate = coefs, `Robust SE` = se)
      print(coef_display, digits = 4)
    } else {
      print(coefs, digits = 4)
    }
  }

  cat(
    "\n(Use summary() for a full table, vcov() for covariance, or $fit for ",
    "the underlying engine object.)\n",
    sep = ""
  )
  invisible(x)
}

#' @rdname mostm-methods
#' @export
summary.mostm <- function(object, ...) {
  validate_mostm(object)
  coefs <- tryCatch(stats::coef(object), error = function(e) NULL)

  coef_table <- NULL
  if (identical(object$engine, "borm")) {
    draws <- object$fit$draws
    if (is.matrix(draws) && ncol(draws) > 0L) {
      coef_table <- cbind(
        Mean = colMeans(draws),
        Median = apply(draws, 2L, stats::median),
        SD = apply(draws, 2L, stats::sd),
        `2.5%` = apply(draws, 2L, stats::quantile, probs = 0.025, names = FALSE),
        `97.5%` = apply(draws, 2L, stats::quantile, probs = 0.975, names = FALSE)
      )
    } else if (is.numeric(coefs) && length(coefs) > 0L) {
      coef_table <- cbind(Estimate = coefs)
    }
  } else if (is.numeric(coefs) && length(coefs) > 0L) {
    if (!is.null(object$vcov$robust)) {
      se <- sqrt(pmax(diag(object$vcov$robust), 0))
      z <- coefs / se
      pvals <- 2 * stats::pnorm(-abs(z))
      coef_table <- cbind(
        Estimate = coefs,
        `Std. Error` = se,
        `z value` = z,
        `Pr(>|z|)` = pvals
      )
    } else {
      coef_table <- cbind(Estimate = coefs)
    }
  }

  vcov_summary <- if (!is.null(object$vcov$info)) {
    list(
      type = object$vcov$info$type,
      cadjust = object$vcov$info$cadjust,
      adjustment_factor = object$vcov$info$adjustment_factor,
      bread_type = object$vcov$info$bread_type
    )
  } else {
    NULL
  }

  ll <- if (!identical(object$engine, "borm")) {
    tryCatch(stats::logLik(object), error = function(e) NULL)
  } else {
    NULL
  }

  structure(
    list(
      call = object$call,
      engine = object$engine,
      settings = object$settings,
      n = mostm_obs_count(object),
      n_clusters = mostm_cluster_count(object),
      vcov_info = vcov_summary,
      coefficients = coef_table,
      logLik = ll,
      n_draws = if (identical(object$engine, "borm") && is.matrix(object$fit$draws)) {
        nrow(object$fit$draws)
      } else {
        NULL
      }
    ),
    class = "summary.mostm"
  )
}

#' @rdname mostm-methods
#' @export
print.summary.mostm <- function(
  x,
  digits = max(3L, getOption("digits") - 3L),
  ...
) {
  print_mostm_header(
    call = x$call,
    engine = x$engine,
    settings = x$settings,
    n_obs = x$n,
    n_clusters = x$n_clusters
  )
  if (!is.null(x$n_draws)) {
    cat("Posterior draws: ", x$n_draws, "\n", sep = "")
  }
  if (!is.null(x$vcov_info)) {
    cat(
      "Variance: cluster-robust (HC type = ",
      x$vcov_info$type,
      ", cadjust = ",
      x$vcov_info$cadjust,
      if (!is.null(x$vcov_info$bread_type)) {
        paste0(", bread = ", x$vcov_info$bread_type)
      } else {
        ""
      },
      ")\n",
      sep = ""
    )
  }
  if (!is.null(x$logLik)) {
    cat("Log-likelihood: ", format(as.numeric(x$logLik), digits = digits + 2L), "\n", sep = "")
  }

  if (!is.null(x$coefficients)) {
    cat("\n")
    if (identical(x$engine, "borm")) {
      cat("Posterior coefficient summary:\n")
      print(x$coefficients, digits = digits)
    } else if ("Pr(>|z|)" %in% colnames(x$coefficients)) {
      cat("Coefficients (cluster-robust SE):\n")
      stats::printCoefmat(
        x$coefficients,
        digits = digits,
        P.values = TRUE,
        has.Pvalue = TRUE
      )
    } else {
      cat("Coefficients:\n")
      print(x$coefficients, digits = digits)
    }
  }

  invisible(x)
}

# Participants with no row left in the fit are silently absent from every result
# otherwise, and a user who expects them in the standardised cohort would not
# know. `$ids` holds every ID; the message shows at most ten.
warn_dropped_participants <- function(ids, id_var, limit = 10L) {
  n <- length(ids)
  shown <- paste(utils::head(ids, limit), collapse = ", ")
  if (n > limit) {
    shown <- paste0(shown, " and ", n - limit, " more")
  }
  several <- n > 1L
  warning(warningCondition(
    paste0(
      n,
      if (several) " participants have" else " participant has",
      " a missing value in a model variable on every row, so ",
      if (several) "they are" else "the participant is",
      " not part of the fit (`",
      id_var,
      "`: ",
      shown,
      "). ",
      if (several) "They are" else "The participant is",
      " left out of predictions from the stored starting rows and out of ",
      "bootstrap resamples."
    ),
    ids = ids,
    class = "mostr_warning_dropped_participants",
    call = NULL
  ))
}

# Capture the values of the arguments a user passed to `mostm()`.
# Bootstrap and FWB refits reuse these values instead of re-evaluating the
# stored call's argument expressions, which may refer to variables that exist
# only in the user's fitting frame or that changed after fitting. Arguments
# evaluated inside `data` (or replaced at refit time) are not captured.
markov_capture_refit_args <- function(call, env, formal_names, ...) {
  skip <- c("data", "subset", "weights", "etastart", "mustart", "offset")
  call_names <- setdiff(names(call)[-1L], "")
  out <- list()

  for (nm in intersect(call_names, setdiff(formal_names, c("...", skip)))) {
    out[nm] <- list(get(nm, envir = env, inherits = FALSE))
  }

  # Treat dot arguments separately, because they are not in formal_names.
  dot_names <- ...names()
  for (i in seq_len(...length())) {
    nm <- dot_names[[i]]
    if (is.null(nm) || is.na(nm) || !nzchar(nm) || nm %in% skip) {
      next
    }
    out[nm] <- list(...elt(i))
  }

  out
}

# Arguments that mostm() handles itself or that every engine fit must keep.
# They cannot be passed to an engine through `...`.
mostm_fixed_args <- function() {
  c(
    names(formals(mostm)),
    "x",
    "y",
    "x.arg",
    "y.arg",
    "offset",
    "setup"
  )
}

# Names of the arguments each engine accepts through `...`. `NULL` means the
# engine's package is not installed.
mostm_engine_args <- function(engine) {
  args <- switch(
    engine,
    orm = c(names(formals(rms::orm)), names(formals(rms::orm.fit))),
    # `form2` is listed although mostm_fit_vglm() no longer takes it, so
    # that mostm_check_vglm_xij() refuses it with its reason instead of the
    # generic "Not an argument" error. `xij` comes from VGAM::vglm.control().
    vglm = c(
      names(formals(mostm_fit_vglm)),
      "form2",
      names(formals(VGAM::vglm.control)),
      names(formals(vglm_categorical_control()))
    ),
    borm = if (
      requireNamespace("rmsb", quietly = TRUE) &&
        exists("borm", envir = asNamespace("rmsb"), inherits = FALSE)
    ) {
      names(formals(rmsb::borm))
    }
  )
  if (is.null(args)) {
    return(NULL)
  }
  setdiff(unique(args), c(mostm_fixed_args(), "..."))
}

mostm_check_engine_args <- function(engine, dots, values) {
  supplied <- names(dots)
  if (length(dots) && (is.null(supplied) || any(supplied == ""))) {
    mostr_abort(
      "Arguments passed to the engine through `...` must be named."
    )
  }
  if ("offset" %in% supplied) {
    stop_unsupported_offset()
  }
  if (engine == "vglm") {
    mostm_check_vglm_xij(values)
  }
  kept <- intersect(supplied, c("x", "y", "x.arg", "y.arg"))
  if (length(kept)) {
    mostr_abort(
      "`mostm()` always keeps the design matrix and response on the fit; ",
      "remove ",
      paste0("`", kept, "`", collapse = ", "),
      "."
    )
  }

  # rmsb::borm() passes other arguments on to the Stan optimizer, so only
  # arguments that belong to another engine are rejected there. The other
  # engines' arguments are looked up only for names the engine does not
  # accept: looking up those of "borm" loads rmsb and rstan, which takes
  # seconds in every orm or vglm fit and bootstrap refit.
  others <- setdiff(markov_engines(), engine)
  rejected <- setdiff(supplied, mostm_engine_args(engine))
  if (length(rejected)) {
    other_args <- lapply(others, mostm_engine_args)
    if (engine == "borm") {
      rejected <- intersect(rejected, unlist(other_args))
    }
  }
  if (length(rejected)) {
    described <- vapply(
      rejected,
      function(arg) {
        owners <- others[vapply(other_args, function(a) arg %in% a, TRUE)]
        if (!length(owners)) {
          return(paste0("`", arg, "`"))
        }
        paste0(
          "`",
          arg,
          "` (an argument of ",
          paste0("`engine = \"", owners, "\"`", collapse = " and "),
          ")"
        )
      },
      character(1)
    )
    mostr_abort(
      "Not an argument of `engine = \"",
      engine,
      "\"`: ",
      paste(described, collapse = ", "),
      ". See `?mostm` for the arguments each engine accepts."
    )
  }

  if (
    engine %in% c("orm", "borm") &&
      !is.null(values$family) &&
      !is.character(values$family)
  ) {
    fitter <- if (engine == "orm") "`rms::orm()`" else "`rmsb::borm()`"
    mostr_abort(
      "For `engine = \"",
      engine,
      "\"`, `family` names the link function of ",
      fitter,
      ", such as \"logistic\". VGAM family objects apply to ",
      "`engine = \"vglm\"`."
    )
  }
  invisible(NULL)
}

# With `xij`, VGAM gives a predictor a different value in each linear
# predictor, taken from the extra design matrix `Xm2` that `form2` builds. The
# SOP recursion, the delta-method results and plot_lp() build only the
# ordinary design matrix, so they would use one column in every linear
# predictor and return wrong probabilities without a warning (issue #45).
# `values` holds the evaluated engine arguments, so a `control` built with
# VGAM::vglm.control(xij = ...) is caught as well. `[[` avoids the partial
# matching of `$`.
mostm_check_vglm_xij <- function(values) {
  control <- values[["control"]]
  has_xij <- !is.null(values[["xij"]]) ||
    (is.list(control) && !is.null(control[["xij"]]))
  if (!has_xij && is.null(values[["form2"]])) {
    return(invisible(NULL))
  }
  arg <- if (has_xij) "xij" else "form2"
  mostr_abort(
    "`",
    arg,
    "` cannot be used with `engine = \"vglm\"`. The state occupancy ",
    "probabilities use one value of each predictor in every linear ",
    "predictor (one per threshold between states), so predictor values ",
    "that differ between thresholds, given by `xij` with the columns that ",
    "`form2` builds, would give wrong probabilities. To let the effect of a ",
    "predictor differ between thresholds, fit a partial proportional odds ",
    "model, for example with ",
    "`family = VGAM::cumulative(reverse = TRUE, parallel = FALSE ~ x)`."
  )
}

# Validate `yde` and `ytrans` arguments for `orm` and `borm` before fitting.
# Both arguments must be given together, and `yde` goes through the same
# Design-based reconstruction as `formula`, so inline factors, data-dependent
# spline/polynomial bases, random effects, strata, and offsets are checked here.
mostm_validate_yde_args <- function(engine, refit_args, time_var, data) {
  yde_formula <- refit_args[["yde"]]
  ytrans_arg <- refit_args[["ytrans"]]
  has_yde <- !is.null(yde_formula)
  has_ytrans <- !is.null(ytrans_arg)
  if (!has_yde && !has_ytrans) {
    return(NULL)
  }
  if (identical(engine, "orm") && !"yde" %in% names(formals(rms::orm))) {
    mostr_abort(
      "`yde` and `ytrans` for `engine = \"orm\"` require `rms` version 8.3-0 ",
      "or newer. Upgrade the 'rms' package."
    )
  }
  if (has_yde && !has_ytrans) {
    mostr_abort(
      "For `engine = \"",
      engine,
      "\"`, `yde` and `ytrans` must be given together: supply `ytrans` ",
      "(a function of the state labels, or `\"all\"`) with `yde`."
    )
  }
  if (!has_yde && has_ytrans) {
    mostr_abort(
      "For `engine = \"",
      engine,
      "\"`, `yde` and `ytrans` must be given together: supply a one-sided ",
      "`yde` formula with `ytrans`."
    )
  }
  if (!inherits(yde_formula, "formula")) {
    mostr_abort("`yde` must be a one-sided formula, for example `yde = ~time`.")
  }
  if (terms_has_offset(stats::terms(yde_formula, specials = "offset", data = data))) {
    stop_unsupported_offset()
  }
  mostm_check_inline_factors(
    yde_formula,
    engine,
    time_var,
    where = "the `yde` formula"
  )
  mostm_check_data_dependent_bases(
    yde_formula,
    engine,
    where = "the `yde` formula"
  )
  mostm_check_random_effects(
    yde_formula,
    engine,
    where = "the `yde` formula"
  )
  mostm_check_strata(
    yde_formula,
    engine,
    where = "the `yde` formula"
  )
  yde_formula
}

# rms::orm() and rmsb::borm() name the design matrix columns of a factor after
# the variable (`x=2`), but stats::model.matrix() names those of a variable
# converted inside the formula after the call (`factor(x)2`). rms then fails
# with "subscript out of bounds", so mostm() rejects such terms before fitting.
mostm_check_inline_factors <- function(
  formula,
  engine,
  time_var,
  where = "the formula"
) {
  # Search RHS only (the response, often `ordered(y)`, is not searched).
  calls <- formula_rhs_calls(
    formula,
    c("factor", "as.factor", "ordered", "as.ordered")
  )
  if (!length(calls)) {
    return(invisible(NULL))
  }
  labels <- unique(vapply(calls, deparse1, character(1)))
  several <- length(labels) > 1L
  fitter <- switch(engine, orm = "`rms::orm()`", borm = "`rmsb::borm()`")

  # A call whose first argument is a variable name gives a concrete example.
  bare <- Filter(function(call) length(call) >= 2L && is.name(call[[2L]]), calls)
  example <- NULL
  if (length(bare)) {
    converted <- bare[[1L]]
    column <- call("$", as.name("data"), converted[[2L]])
    converted[[2L]] <- column
    example <- deparse1(call("<-", column, converted))
  }

  converts_time <- is.character(time_var) &&
    any(vapply(calls, function(call) any(time_var %in% all.vars(call)), TRUE))

  mostr_abort(
    fitter,
    " cannot fit ",
    if (several) {
      "variables that are converted to factors"
    } else {
      "a variable that is converted to a factor"
    },
    " inside ",
    where,
    ": ",
    format_sop_visit_list(paste0("`", labels, "`")),
    ". Create ",
    if (several) "each factor" else "the factor",
    " as a column of `data` and use that column in ",
    where,
    " instead",
    if (!is.null(example)) paste0(", for example `", example, "`"),
    ".",
    if (converts_time) {
      paste0(
        " To use time as a factor, store it as a factor column of `data` ",
        "and set `first_followup_time` to the level of the first visit ",
        "after baseline, for example `first_followup_time = \"1\"`. See the ",
        "article on time as a factor: ",
        "https://scjohannes.github.io/mostr/articles/factor-time-orm-sops.html"
      )
    }
  )
}

# The rows of `data` that `subset` selects, as row numbers; all rows without
# `subset`. A missing value in a logical `subset` drops the row, as in the
# engines.
mostm_subset_row_index <- function(subset_rows, n) {
  if (is.null(subset_rows)) {
    return(seq_len(n))
  }
  if (is.logical(subset_rows)) {
    return(which(rep_len(subset_rows, n)))
  }
  seq_len(n)[subset_rows]
}

# `splines::ns()`, `splines::bs()` and `stats::poly()` choose their knots or
# orthogonal polynomials from the data they are evaluated on. `rms::orm()` and
# `rmsb::borm()` keep only the formula, so mostr's orm and borm design matrices
# evaluate these terms again on the prediction rows and get another basis,
# without any error. Measured on 2026-11-13
# (benchmarks/local/settings-refactor/spline-covariates.R): with `ns(age, 3)`
# for a covariate, the design matrix of 40 profiles differed from the fitted
# one by up to 0.42 and their average SOPs by up to 0.042; `bs()` and `poly()`
# were as wrong, and one profile could even fail. `rms::rcs()` and `rms::pol()`
# store their knots or powers and agreed exactly. VGAM keeps the fitted basis,
# so `engine = "vglm"` is not checked. `poly(raw = TRUE)` has no data-dependent
# part and is allowed.
mostm_check_data_dependent_bases <- function(formula, engine, where = NULL) {
  calls <- formula_rhs_calls(formula, c("ns", "bs", "poly"))
  calls <- Filter(
    function(call) {
      fun <- call[[1L]]
      name <- as.character(if (is.call(fun)) fun[[3L]] else fun)
      if (!identical(name, "poly")) {
        return(TRUE)
      }
      matched <- tryCatch(
        match.call(stats::poly, call),
        error = function(e) call
      )
      !isTRUE(matched$raw)
    },
    calls
  )
  if (!length(calls)) {
    return(invisible(NULL))
  }
  labels <- unique(vapply(calls, deparse1, character(1)))
  fitter <- switch(engine, orm = "`rms::orm()`", borm = "`rmsb::borm()`")
  first <- calls[[1L]]
  variable <- if (length(first) >= 2L && is.name(first[[2L]])) {
    as.character(first[[2L]])
  } else {
    "x"
  }
  mostr_abort(
    "With ",
    fitter,
    ", ",
    format_sop_visit_list(paste0("`", labels, "`")),
    if (!is.null(where)) paste0(" in ", where),
    if (length(labels) == 1L) " would be" else " would each be",
    " evaluated again on the prediction rows, which gives a different basis ",
    "without any error, so the state occupancy probabilities would be ",
    "wrong. Use `rms::rcs()` for a spline, for example `rcs(",
    variable,
    ", 4)`, or `rms::pol()` for a polynomial, for example `pol(",
    variable,
    ", 2)`: both keep the knots or terms of the fit. `engine = \"vglm\"` ",
    "keeps the fitted basis of these terms."
  )
}

# rms 8.2 and later fit `cluster()` and `mix_re()` terms as random effects, and
# state occupancy probabilities from such a fit would be wrong without any
# message. VGAM::vglm() fits these terms as ordinary predictors, and
# rmsb::borm() recognizes a bare `cluster(id)` in the main formula as a normal
# random intercept, while `mix_re()` outputs unscaled `gamma_raw` that mostr
# does not support. mostm() therefore rejects unsupported random-effect terms
# before fitting. The variable in a bare `cluster()` need not be the
# participant ID: predictions look up random intercepts by that variable
# (`borm_cluster_var()`).
mostm_check_random_effects <- function(
  formula,
  engine,
  where = "the formula"
) {
  calls <- formula_rhs_calls(formula, c("cluster", "mix_re"))
  allow_bare_cluster <- identical(engine, "borm") &&
    identical(where, "the formula")
  if (allow_bare_cluster) {
    calls <- Filter(
      function(call) !identical(call[[1L]], as.name("cluster")),
      calls
    )
  }
  if (!length(calls)) {
    return(invisible(NULL))
  }
  labels <- unique(vapply(calls, deparse1, character(1)))
  several <- length(labels) > 1L
  formatted <- format_sop_visit_list(paste0("`", labels, "`"))

  if (identical(engine, "borm")) {
    has_mix_re <- any(vapply(
      calls,
      function(call) {
        fun <- call[[1L]]
        name <- as.character(if (is.call(fun)) fun[[3L]] else fun)
        identical(name, "mix_re")
      },
      logical(1)
    ))
    if (!identical(where, "the formula")) {
      mostr_abort(
        "Random-effect terms (",
        formatted,
        ") are not allowed in ",
        where,
        ". For a random intercept with `engine = \"borm\"`, write bare ",
        "`cluster(id)` in the main formula."
      )
    }
    if (has_mix_re) {
      mostr_abort(
        "Only normal random intercepts via bare `cluster()` are supported for ",
        "`engine = \"borm\"`; ",
        formatted,
        if (several) " are" else " is",
        " not supported (dual-sigma `mix_re()` random effects are refused). ",
        "For a random intercept for each participant, write `cluster(id)` ",
        "without a package prefix and attach rms and rmsb with `library()`."
      )
    }
    mostr_abort(
      "`rmsb::borm()` would fit ",
      formatted,
      if (several) {
        " as ordinary predictors rather than random effects. "
      } else {
        " as an ordinary predictor rather than a random effect. "
      },
      "For a random intercept for each participant, write `cluster(id)` without ",
      "a package prefix and attach rms and rmsb with `library()`. Other ",
      "random-effect terms, such as `mix_re()`, are not supported."
    )
  }

  mostr_abort(
    "`engine = \"",
    engine,
    "\"` does not support random effects, so remove ",
    formatted,
    " from ",
    where,
    ". ",
    if (engine == "orm") {
      paste0(
        "State occupancy probabilities from such a fit would describe only a ",
        "participant whose random effect is 0, which is not the average over ",
        "participants. "
      )
    } else if (several) {
      "`VGAM::vglm()` would fit such terms as ordinary predictors. "
    } else {
      "`VGAM::vglm()` would fit such a term as an ordinary predictor. "
    },
    "`id_var` already gives standard errors that allow for correlation ",
    "between the transitions of one participant. For a random intercept for each ",
    "participant, use `engine = \"borm\"` with `cluster(id)` in the formula."
  )
}

# `strat()` gives each stratum of a Cox model (`rms::cph()`) its own baseline
# hazard; it has no meaning for the ordinal models mostm() fits, and none of
# the engines refuses it (issue #59). Measured on 91facf9: `rms::orm()` and
# `rmsb::borm()` fit `strat(g)` with `g` left out of the model and no warning,
# and `VGAM::vglm()` fits `g` as an ordinary predictor named `strat(g)b`.
# mostm() therefore rejects these terms before fitting, for every engine. Only
# calls count, so a column named `strat` is still an ordinary predictor.
mostm_check_strata <- function(formula, engine, where = "the formula") {
  calls <- formula_rhs_calls(formula, "strat")
  if (!length(calls)) {
    return(invisible(NULL))
  }
  labels <- unique(vapply(calls, deparse1, character(1)))
  several <- length(labels) > 1L
  first <- calls[[1L]]
  variable <- if (length(first) >= 2L && is.name(first[[2L]])) {
    as.character(first[[2L]])
  } else {
    "x"
  }
  fitter <- switch(
    engine,
    orm = "`rms::orm()`",
    vglm = "`VGAM::vglm()`",
    borm = "`rmsb::borm()`"
  )
  consequence <- if (engine == "vglm" && several) {
    " would fit these variables as ordinary predictors, not a stratified model. "
  } else if (engine == "vglm") {
    " would fit the variable as an ordinary predictor, not a stratified model. "
  } else if (several) {
    " would leave these variables out of the model without a warning. "
  } else {
    " would leave the variable out of the model without a warning. "
  }
  ppo_engines <- switch(
    engine,
    orm = paste0(
      "use `yde = ~", variable, "` with `ytrans = ...` (or `ytrans = \"all\"`), ",
      "or `engine = \"vglm\"` with `family = VGAM::cumulative(reverse = TRUE, ",
      "parallel = FALSE ~ ", variable, ")`."
    ),
    vglm = paste0(
      "use `family = VGAM::cumulative(reverse = TRUE, parallel = FALSE ~ ",
      variable, ")`."
    ),
    borm = paste0(
      "use `yde = ~", variable, "` with `ytrans = ...` (or `ytrans = \"all\"`)."
    )
  )
  mostr_abort(
    format_sop_visit_list(paste0("`", labels, "`")),
    if (!identical(where, "the formula")) paste0(" in ", where),
    if (several) " have" else " has",
    " no meaning in the ordinal models that `mostm()` fits. `strat()` is for ",
    "Cox models fitted with `rms::cph()`, which give each stratum its own ",
    "baseline hazard. ",
    fitter,
    consequence,
    if (several) {
      "To adjust for a variable, write it as an ordinary covariate, "
    } else {
      "To adjust for it, write it as an ordinary covariate, "
    },
    "for example `+ ",
    variable,
    "`. To let the effect of `",
    variable,
    "` differ between the thresholds between states (partial proportional ",
    "odds), ",
    ppo_engines
  )
}

# Refuse `Ocens()` calls on the response (LHS) of `formula` for all engines.
mostm_check_ocens <- function(formula) {
  if (!inherits(formula, "formula") || length(formula) < 3L) {
    return(invisible(NULL))
  }
  if (length(expr_calls(formula[[2L]], "Ocens"))) {
    stop_unsupported_ocens()
  }
  invisible(NULL)
}

# Calls to `functions`, with or without a package prefix, anywhere inside `expr`.
# A matching call is not searched further.
expr_calls <- function(expr, functions) {
  if (!is.call(expr)) {
    return(list())
  }
  find_calls <- function(node) {
    fun <- node[[1L]]
    if (
      is.call(fun) &&
        length(fun) == 3L &&
        is.name(fun[[1L]]) &&
        as.character(fun[[1L]]) %in% c("::", ":::")
    ) {
      fun <- fun[[3L]]
    }
    if (is.name(fun) && as.character(fun) %in% functions) {
      return(list(node))
    }
    args <- Filter(is.call, as.list(node)[-1L])
    unlist(lapply(args, find_calls), recursive = FALSE)
  }
  find_calls(expr)
}

# Calls to `functions`, with or without a package prefix, on the right-hand side
# of `formula`, wherever they appear. A matching call is not searched further.
formula_rhs_calls <- function(formula, functions) {
  expr_calls(formula[[length(formula)]], functions)
}
