# Fitting entry point for Markov ordinal state transition models.

#' Fit a Markov ordinal state transition model
#'
#' `mostm()` fits a model for the transitions between ordinal states, such as
#' daily health states of hospitalized patients, and stores the data that
#' [sops()], [avg_sops()], [state_time()], [avg_comparisons()], [inferences()],
#' and the plotting functions need. Each row of `data` is one transition: the
#' response is a patient's state at one visit, and the predictors usually
#' include the state at the previous visit (`yprev`), time, and treatment.
#'
#' The model is a cumulative logit (proportional odds) model. `engine`
#' chooses how it is fitted:
#'
#' * `"mostr"` (the default) uses `mostr`'s built-in cumulative logit engine,
#'   implemented in compiled C++ with standard base R formula handling
#'   (`stats::model.frame()` and `stats::model.matrix()`). It requires no
#'   external modeling packages and supports:
#'   - standard base R basis functions (`splines::ns()`, `splines::bs()`,
#'     `stats::poly()`, inline `factor()`),
#'   - self-tuning penalized cubic splines `s(x)` (and smooth interactions such
#'     as `tx * s(time)`) directly inside `formula`, and
#'   - guaranteed non-crossing partial proportional odds via `non_po = ~ ...`,
#'     which parameterizes adjacent threshold spacings on the log scale so
#'     thresholds can never cross and predicted state probabilities can never
#'     be negative (see "Penalized splines and non-proportional odds" below and
#'     [the splines and non-proportional-odds article](https://scjohannes.github.io/mostr/articles/splines-and-non-proportional-odds.html)).
#'   For confidence intervals on `"mostr"` fits, use `inferences()` with
#'   `method = "mvn"`, `"bootstrap"`, or `"fwb"` (analytical `method = "delta"`
#'   is available only for `"orm"` and `"vglm"` fits).
#' * `"orm"` fits by maximum likelihood with [rms::orm()]. This engine needs
#'   the rms package.
#' * `"vglm"` fits by maximum likelihood with [VGAM::vglm()]. Use it for a
#'   partial proportional odds model, in which some predictors have a separate
#'   effect at each threshold between states: supply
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
#'   odds model as `"mostr"` and `"orm"`, so changing `engine` is enough to
#'   compare them.
#' * `"bmostr"` fits a Bayesian cumulative logit model using `stanli` (Stan NUTS
#'   without requiring CmdStan or C++ compilation). It supports the same
#'   penalized cubic splines `s()` and guaranteed non-crossing log-spacing
#'   `non_po = ~ ...` formulas as `"mostr"`, plus lme4-style uncorrelated random
#'   effects (`(1 | g)`, nested `(1 | g1 / g2)`, `(1 + x || g)`, and
#'   `(0 + x | g)`). Use [default_priors()] to inspect the default priors and
#'   overridable parameter names for `prior = list(...)`. Posterior SOPs, state
#'   times, and comparisons automatically use fitted random-effect draws for
#'   observed levels and integrate out unseen or nuisance random effects via
#'   9-point Gauss-Hermite quadrature (pass `re_mode = "marginal"` or
#'   `include_re = FALSE` to marginalize nuisance random effects while keeping
#'   conditioned `by` subgroup effects at their fitted draws). See
#'   [the Bayesian bmostr article](https://scjohannes.github.io/mostr/articles/bayesian-bmostr.html)
#'   for worked examples of priors, MCMC diagnostics, and posterior predictive
#'   checks.
#' * `"blrm"` fits a Bayesian model with [rmsb::blrm()], which samples from the
#'   posterior distribution with Stan. This engine needs the rmsb package.
#'   For a partial proportional odds model, name the predictors whose effect
#'   differs between thresholds in a `ppo` formula, such as `ppo = ~time`,
#'   and give `cppo`, a function that sets how that effect changes from one
#'   threshold to the next: the effect at the threshold above state \eqn{j}
#'   is the `ppo` coefficient times `cppo`'s value for state \eqn{j + 1}.
#'   `ppo` needs `cppo`: without it, [rmsb::blrm()] fits a separate effect
#'   at every threshold, which [sops()] and the other functions that use the
#'   fit can't use, so `mostm()` stops. [rmsb::blrm()] calls `cppo` once,
#'   with the labels of all states, and it must return one number for each
#'   state. For a factor response, such as `ordered(y)`, the labels are
#'   character strings, so convert them: `cppo = function(y) as.numeric(y)`
#'   makes the effect grow linearly with the state number.
#'
#' In a partial proportional odds model the thresholds (cut-points) between
#' states move with the predictors that have a separate effect at each
#' threshold, so for some covariate values, often outside the range of the
#' data, two thresholds can cross. The model then gives a negative probability
#' for a state, and state occupancy probabilities aren't defined. [sops()],
#' [avg_sops()], [state_time()], [comparisons()] and the other functions that
#' use the fit stop with an error that says for how many profiles and at which
#' time this happens; for `"blrm"` fits it also says in how many posterior
#' draws, and [inferences()] says in how many simulation draws or bootstrap
#' samples. They never set the negative probability to zero. Check the
#' covariate values of those profiles, or simplify the terms with a separate
#' effect at each threshold. A negative value between \eqn{-10^{-10}} and zero
#' comes from rounding, not from crossed thresholds, and is set to zero.
#'
#' @param formula A model formula with the current state as the response, for
#'   example `ordered(y) ~ yprev + splines::ns(time, 4) + tx`. Offsets are not
#'   supported. For the `"orm"` and `"blrm"` engines, categorical predictors,
#'   including time, must be factor or character columns of `data` rather
#'   than converted with `factor()` inside the formula; for factor time, also
#'   set `first_followup_time`. Random-effect terms are available for the
#'   `"bmostr"` and `"blrm"` engines; see "Random effects" below. Stratification terms,
#'   `strat(g)` or `rms::strat(g)`, are errors for every engine: they give
#'   each stratum its own baseline hazard in a Cox model fitted with
#'   [rms::cph()] and have no meaning for an ordinal model. Enter `g` as an
#'   ordinary covariate instead; to let its effect differ between the
#'   thresholds between states, use partial proportional odds with
#'   `engine = "vglm"` or `"blrm"`.
#'
#'   Time terms are written inline, for example `splines::ns(time, 4)`,
#'   `log(time)`, or `rms::rcs(time, 4)`; the prediction functions evaluate
#'   them at each requested time. For the `"orm"` and `"blrm"` engines, use
#'   `rms::rcs()` and `rms::pol()` rather than `splines::ns()`,
#'   `splines::bs()` or `stats::poly()`, for time and for any other variable:
#'   rms evaluates the latter again on the prediction rows, which gives a
#'   different basis, so `mostm()` refuses them. The `"mostr"` and `"vglm"`
#'   engines preserve the fitted basis attributes (`predvars`) and support
#'   `splines::ns()`, `splines::bs()`, `stats::poly()`, and inline `factor()`
#'   terms natively. For `"blrm"`, both rules apply to the `ppo` formula as
#'   well.
#' @param data A data frame with one row per patient and visit.
#' @param ... Arguments for the engine, given by name. Each must be an
#'   argument of the chosen engine; an argument that belongs to a different
#'   engine is an error that names the engine it belongs to.
#'   * `"mostr"`: native solver and regularization arguments: `maxit`, `eps`,
#'     `gradtol`, `abstol`, `minstepsize`, `maxetastep`, `scale`, `initial`,
#'     `penalty`, `penalty.matrix`, `var.penalty`, `normwt`, `na.action`,
#'     `linear.predictors`, plus penalized spline / `non_po` controls
#'     `non_po_sp` (optional fixed smoothing parameter for bare `non_po` terms),
#'     `quasi_reml` (logical, default `TRUE`, applies patient-clustered
#'     dispersion protection when selecting smoothing parameters),
#'     `unconditional_vcov` (logical, default `TRUE`, adds smoothing-parameter
#'     selection uncertainty to `vcov(fit)`), `max_outer`, and `reml_tol`.
#'   * `"orm"`: arguments of [rms::orm()] and [rms::orm.fit()], such as
#'     `penalty`, `maxit`, or `na.action`.
#'   * `"vglm"`: arguments of [VGAM::vglm()], such as `family`, `constraints`,
#'     `coefstart`, or `control`, and of [VGAM::vglm.control()], such as
#'     `maxit` or `trace`. `family` defaults to
#'     `VGAM::cumulative(reverse = TRUE, parallel = TRUE)`. `xij` and `form2`
#'     are not accepted, neither directly nor inside `control`: VGAM uses them
#'     to give a predictor a different value at each threshold between states,
#'     but the state occupancy probabilities use one value of each predictor
#'     at every threshold.
#'   * `"bmostr"`: Bayesian sampling and prior controls: `prior` (named list of
#'     prior overrides; inspect names with [default_priors()]), `sample_prior`
#'     (`"no"` or `"only"` for prior predictive checks), `chains` (default `4L`),
#'     `iter_warmup` (default `500L`), `iter_sampling` (default `500L`),
#'     `parallel_chains` (defaults to `getOption("mostr.threads", 1L)`), `seed`,
#'     `adapt_delta` (default `0.90`), `max_treedepth` (default `10L`),
#'     `refresh` (default `0L`), and `compress` (logical, default `TRUE`, exact
#'     sufficient-statistics row compression).
#'   * `"blrm"`: arguments of [rmsb::blrm()], such as `ppo` and `cppo` (which
#'     must be given together; see the description above), `iter`,
#'     `warmup`, `chains`, the prior settings `conc` and `psigma`, or
#'     `backend`, which chooses between rstan and cmdstan. Settings of the
#'     Stan sampler that [rmsb::blrm()] has no argument for go in
#'     `sampling.args`: for example, `sampling.args = list(seed = 123)` makes
#'     the posterior draws reproducible, and `cores = 4` in the same list runs
#'     four chains in parallel. Without `cores` or `options(mc.cores = ...)`,
#'     the chains run one after another. Other arguments are passed on by
#'     [rmsb::blrm()] to the Stan optimizer only, which finds the posterior
#'     mode before sampling, so a `seed` given directly to `mostm()` does not
#'     make the draws reproducible.
#'
#'   The design matrix and response are always kept on the fit, because the
#'   state occupancy and inference functions need them, so the engine
#'   arguments that control this (`x` and `y` for rms and rmsb, `x.arg` and
#'   `y.arg` for VGAM) are not accepted.
#' @param engine The fitting engine: `"mostr"` (the default), `"orm"`,
#'   `"vglm"`, `"blrm"`, or `"bmostr"`. See the description above.
#' @param non_po Optional one-sided formula specifying predictors whose effects
#'   may vary across the thresholds between ordinal states (partial
#'   proportional odds), available for `engine = "mostr"` and
#'   `engine = "bmostr"`. For example,
#'   `non_po = ~ tx`, `non_po = ~ tx + time`, or `non_po = ~ tx + s(time)`.
#'   Every variable in `non_po` must also appear on the right-hand side of
#'   `formula`. See "Penalized splines and non-proportional odds" below.
#' @param id_var Name of the column in `data` that identifies patients, for
#'   example `"id"`. It is required, because the rows of one patient belong
#'   together: `mostm()` uses it to store each patient's starting row for
#'   automatic predictions, the `"mostr"`, `"orm"`, and `"vglm"` engines use
#'   it for standard errors that allow for correlation between the transitions
#'   of one patient, and the bootstrap resamples or reweights whole patients by
#'   it.
#' @param time_var Name of the time column in `data`. It is used to find each
#'   patient's starting row, and [sops()] and the other prediction functions
#'   set this column to each requested visit.
#' @param p_var Name of the column in `data` that holds each patient's state at
#'   the previous visit, `"yprev"` by default. Like a supplied name, the
#'   default must be a column of `data`. The prediction functions replace
#'   it with each possible previous state as they move from visit to visit.
#' @param p2_var For a second-order model, the name of the column that holds
#'   each patient's state two visits back, for example `"ypprev"`. `NULL` (the
#'   default) fits a first-order model, in which the next state depends only on
#'   the previous one. The prediction functions take it from the fit, as they
#'   do `id_var`, `time_var` and `p_var`, and then use second-order
#'   calculations. Without it, a column with the older state in the formula
#'   would be held at each patient's starting value.
#' @param absorb The absorbing states, such as death: states that a patient
#'   never leaves, given as state labels, for example `absorb = "8"` or
#'   `absorb = c("home", "dead")`. The prediction functions keep a patient who
#'   reaches one of them there, and they never predict a transition out of
#'   it. `NULL` (the default) means that no state is absorbing. See
#'   "Absorbing states" below.
#' @param gap_var Name of the column that holds the time since each
#'   patient's previous visit, if the model includes it, for example `"gap"`.
#'   The prediction functions set this column to the difference between
#'   consecutive requested times, so the visits in `times` may be spaced
#'   unevenly. Time must be numeric. See "Time since the previous visit"
#'   below.
#' @param first_followup_time Time of the first visit after baseline. Each
#'   patient's row at this time is their starting row for automatic
#'   predictions. For numeric time, `NULL` (the default) uses 1, time may not
#'   be below 1, and a value you supply must be the earliest time in the data.
#'   Factor and character time need an explicit value, such as `"day 1"`.
#' @param weights Optional non-negative row weights: a column of `data` or a
#'   vector with one value per row of `data`. `engine = "vglm"` needs
#'   positive weights on the rows it fits. Not available for
#'   `engine = "blrm"`. The weights are used only to fit the model:
#'   [avg_sops()], [avg_state_time()], and [avg_comparisons()] give every
#'   profile the same weight, and [inferences()] offers only conditional
#'   variance for a weighted fit.
#' @param subset Optional selection of the rows of `data` to fit, as a logical
#'   expression evaluated in `data`, for example `time <= 28`.
#' @param type Small-sample correction of the patient-clustered standard
#'   errors of the `"mostr"`, `"orm"`, and `"vglm"` engines. `"HC0"` (the
#'   default) applies none. `"HC1"` multiplies the variance by
#'   \eqn{(m - 1) / (m - p)}, where \eqn{m} is the number of fitted rows with
#'   positive weight and \eqn{p} is the number of model coefficients.
#' @param cadjust Logical. Multiply the patient-clustered variance of the
#'   `"mostr"`, `"orm"`, and `"vglm"` engines by \eqn{n / (n - 1)}, where
#'   \eqn{n} is the number of patients? `NULL` (the default) applies this
#'   correction. It is independent of `type`, so `type = "HC1"` with
#'   `cadjust = TRUE` applies both factors.
#' @param missing_states What to do with visits whose state is not observed:
#'   a missing state, a missing previous state, or a range of states given
#'   with `Ocens(lower, upper)`. `"average"` sums over all sequences of states
#'   the patient could have passed through at those visits; it is available
#'   for `engine = "mostr"` and `engine = "bmostr"` and is their default.
#'   `"drop"` leaves out every row with a missing state or previous state.
#'   The `"orm"`, `"vglm"`, and `"blrm"` engines can only drop these rows
#'   (when `missing_states = "drop"` is explicitly requested for plain `NA`
#'   states). The argument has no effect when every state is observed. See
#'   "Unobserved states" below.
#' @param start_states Optional vector of non-absorbing state labels that a
#'   patient whose first previous state (`p_var` on their first row) is
#'   missing can have started in, for example `start_states = 1:3`. When
#'   `NULL` (the default), a patient's leading rows before their first
#'   recorded state are dropped. When given, each such patient enters the
#'   likelihood as a weighted sum over `start_states`, and enters [sops()],
#'   [avg_sops()], and the other prediction functions as a weighted mix whose
#'   weights are updated by the patient's follow-up record (for stored
#'   patients) or predicted from `start_formula` (for supplied `newdata`).
#'   Available for `engine = "mostr"` and `engine = "bmostr"` with
#'   `missing_states = "average"`. See "Unknown starting states" below.
#' @param start_formula One-sided formula for the starting-state weights used
#'   with `start_states`, such as `~ 1` (the default) or `~ age + site` or
#'   `~ s(age) + site`. For `engine = "mostr"`, `~ 1` uses Dirichlet(0.5)-smoothed
#'   frequencies inside `start_states` and covariate formulas fit a case-weighted
#'   proportional-odds model with automatic REML shrinkage. For
#'   `engine = "bmostr"`, the starting-state model is estimated jointly inside the
#'   same Stan model (inspect priors with [default_priors()]). Supplying
#'   `start_formula` without `start_states` is an error. Covariates must be
#'   baseline values known before the first visit and time-invariant within
#'   each patient. See "Unknown starting states" below.
#'
#' @details
#' ## Starting rows
#'
#' Functions such as [sops()] and [avg_sops()] predict, by default, from each
#' fitted patient's row at `first_followup_time`. `mostm()` keeps these rows
#' before rows with a missing response are dropped, so a patient whose first
#' outcome is missing still has a starting row, as long as the patient has at
#' least one fitted transition. The starting row needs the patient ID, every
#' predictor of the model, the time, and the previous state; the response may
#' be missing. A fitted patient without a complete starting row is an error
#' when predictions are made: a later row is never used instead. Patients
#' without any fitted transition are not part of the fitted cohort.
#'
#' ## Unobserved states
#'
#' When a patient's state is not recorded at some visits, keep one row per
#' visit in time order with `NA` at unobserved visits and `NA` in `p_var` on
#' the row after each unobserved or interval-censored visit (do not carry the
#' last observed state forward). With `missing_states = "average"` (the default
#' for `engine = "mostr"` and `engine = "bmostr"`), each run of visits touching
#' an unobserved state contributes the exact sum of transition probabilities
#' over all permitted state sequences:
#'
#' * Plain `NA` between two recorded visits permits all non-absorbing states.
#' * Plain `NA` after a patient's last recorded visit permits all states and is
#'   trimmed without biasing toward survival.
#' * Interval-censored states can be written on the left-hand side as
#'   `Ocens(lower, upper)`, where `lower` and `upper` are columns of `data`
#'   (both factors with identical levels, or both numeric with optional
#'   `-Inf` / `Inf` open ends; both `NA` marks an unrecorded visit).
#'
#' Both `engine = "mostr"` and `engine = "bmostr"` support unobserved states
#' and `Ocens()` together with proportional-odds models, penalized splines
#' `s()`, guaranteed non-crossing `non_po = ~ ...`, and irregular or sparse
#' visit schedules (including schedules with zero consecutive observed visits).
#' `engine = "mostr"` computes patient-clustered standard errors directly from
#' the path-likelihood scores; `engine = "bmostr"` also supports all
#' uncorrelated random-effect terms (`(1 | center)`, `(1 | id)`, nested
#' `(1 | center / id)`, `(1 + x || g)`, `(0 + x | g)`) and forward-simulated
#' [posterior_predict()] checks. The external engines (`"orm"`, `"vglm"`,
#' `"blrm"`) can only drop incomplete rows (requiring explicit
#' `missing_states = "drop"` for plain `NA`, and refusing `Ocens()`,
#' `start_states`, and `start_formula`). Second-order models (`p2_var`) cannot
#' be combined with unobserved states. See
#' [the unobserved states article](https://scjohannes.github.io/mostr/articles/missing-states.html)
#' for worked frequentist and Bayesian examples.
#'
#' ## Unknown starting states
#'
#' When a patient's first row has a missing previous state (`p_var`),
#' `start_states` names the non-absorbing states they could have started in
#' (covering every recorded starting state). For `engine = "mostr"`,
#' starting-state weights \eqn{w_{ij}} are estimated once from patients with a
#' recorded starting state (using Dirichlet(0.5)-smoothed frequencies under
#' `start_formula = ~ 1`, or a case-weighted proportional-odds model with
#' automatic REML shrinkage under covariate or `s()` `start_formula`) and held
#' fixed during the transition fit (re-estimated in each resample under
#' `inferences(method = "bootstrap")` or `"fwb"`). For `engine = "bmostr"`,
#' `start_formula` is sampled jointly inside the same Stan model as the
#' transition parameters (with priors `intercept_start`, `b_start`, and
#' `sds_start` inspectable via [default_priors()]), so uncertainty in the
#' starting-state distribution propagates automatically into every posterior
#' draw. Downstream predictions on the stored cohort update each patient's
#' weights by their own follow-up record; predictions on user-supplied
#' `newdata` use the prior weights \eqn{w_{ij}}. See
#' [the unobserved states article](https://scjohannes.github.io/mostr/articles/missing-states.html).
#'
#' ## Patients left out of the fit
#'
#' The engine drops every row with a missing value in a model variable (the
#' response, the previous state, or a predictor). A patient who loses only
#' some rows stays in the fit. A patient who loses every row is not part of
#' the fit, and `mostm()` warns and names them (a warning of class
#' `mostr_warning_dropped_patients`, whose `ids` field holds all their IDs).
#' These patients are left out of predictions from the stored starting rows
#' and out of the patients that bootstrap and fractional weighted bootstrap
#' resample in [inferences()], so every draw standardises over the same
#' patients as the estimate. Patients whose rows are all excluded by `subset`
#' are not named: you left them out on purpose.
#'
#' ## Absorbing states
#'
#' A patient who reaches an absorbing state, such as death, stays there. The
#' data therefore contain transitions into it but none out of it, and the
#' model can't say what happens after it. Name such states in `absorb`: the
#' prediction functions then keep the probability of being in them, and
#' predict transitions only from the other states. `mostm()` never works out
#' the absorbing states from the data, because a state that is seen only as
#' an outcome, at a patient's last visit, need not be absorbing.
#'
#' `mostm()` checks `absorb` against the fitted rows of `data`:
#'
#' * Each label must be a state of the response.
#' * No fitted row may have an absorbing state as its previous state
#'   (`p_var`) or, for a second-order model, as the state two visits back
#'   (`p2_var`): a patient in an absorbing state has no further transitions.
#'   Remove such rows first; [prepare_markov_data()] does this for the
#'   previous state.
#' * A state that occurs as an outcome but never as a previous state, and is
#'   not named in `absorb`, gives a warning: it may be absorbing. Without
#'   `absorb`, a model with a numeric previous state, such as
#'   `rms::rcs(yprev, 4)`, predicts transitions out of such a state from the
#'   other states' transitions, so dead patients can come back to life. With
#'   a factor previous state, the prediction functions stop instead, because
#'   the model has no coefficient for that previous state.
#'
#' Bootstrap refits keep the absorbing states of the fit. A resample in which
#' no patient reaches one of them has no transitions into it, so its refit
#' leaves that state out, and the state's probability is 0 in that resample.
#'
#' ## Time since the previous visit
#'
#' When visits are spaced unevenly, the model can include the time since each
#' patient's previous visit as a predictor, in a column named by `gap_var`.
#' The prediction functions then set that column for every transition: to the
#' difference between the requested time and the one before it, and, for the
#' first requested time, to that time itself, that is, the time since time 0.
#' So with numeric time and `times = c(1, 2, 4, 7)`, the gaps are 1, 1, 2 and
#' 3. A patient's first visit after baseline in the fitted data should
#' therefore have a gap equal to its time.
#'
#' `mostm()` checks that the gap column is numeric, that time is numeric, and
#' that on every row after a patient's first the gap equals the time since
#' the patient's previous row, so that both columns use the same unit. Factor
#' or character time can't be used with `gap_var`, because visit labels don't
#' say how much time passes between visits.
#'
#' ## Weights and subsets
#'
#' `weights` and `subset` are evaluated once, first in `data` and then where
#' `mostm()` was called, so they can refer to vectors outside `data`. The
#' weights must be finite and non-negative. `engine = "mostr"` and
#' `engine = "orm"` fit a row with zero weight as if it were left out;
#' `engine = "vglm"` cannot fit such a row, so leave it out with `subset`. The
#' data stored on the fit contain only the rows selected by `subset`, and each
#' row keeps its weight, so bootstrap refits resample rows together with their
#' weights.
#'
#' ## Penalized splines and non-proportional odds (`engine = "mostr"`)
#'
#' With `engine = "mostr"`, you can include self-tuning penalized natural cubic
#' splines `s(x, k = NULL, sp = NULL)` directly in `formula` without attaching
#' any external package (`s()` is parsed as a formula special and is not
#' exported, so it never masks `mgcv::s()` or `brms::s()`):
#'
#' * `x` must be numeric with at least 3 distinct values (binary and categorical
#'   predictors belong directly in the formula without `s()`).
#' * `k` sets the maximum basis size (default `min(10, n_unique)`): one
#'   unpenalized linear term plus `k - 2` penalized curved modes that shrink
#'   toward a straight line when the relationship is linear.
#' * Smooth interactions such as `tx * s(time)` keep main effects of `tx` and
#'   linear `time` unpenalized while shrinking the entire interaction deviation
#'   (both linear and curved parts) toward zero when treatment does not vary
#'   over time.
#' * `sp = NULL` (the default) selects smoothing parameters automatically by
#'   Laplace-REML with patient-clustered dispersion protection (`quasi_reml`);
#'   pass a non-negative number to fix `sp`.
#'
#' To relax proportional odds without risking crossed thresholds or negative
#' state probabilities, pass a one-sided formula to `non_po`. With \eqn{K}
#' observed states (\eqn{M = K - 1} thresholds and \eqn{G = K - 2} adjacent
#' spacings), the model anchors a middle threshold with the location linear
#' predictor and models the \eqn{G} adjacent spacings on the log scale,
#' \eqn{\Delta_{i,g} = \exp(u_{i,g}) > 0}, so the thresholds always remain
#' strictly ordered. Each term in `non_po` is penalized toward zero (pure
#' proportional odds):
#'
#' * Bare terms such as `non_po = ~ tx` or `non_po = ~ tx + time` use up to
#'   `min(G, 10)` basis functions across state spacings (`I_G` when
#'   \eqn{G \le 10}, recovering both smooth trends and sharp 1- or 2-threshold
#'   steps, and a smooth low-rank basis when \eqn{G > 10}).
#' * `s(tx, k = 5)` on a binary or categorical variable inside `non_po` sets
#'   the maximum state-axis basis size to `min(G, k)` (`k = 1` gives an exact
#'   1-df location-scale tilt).
#' * `s(time)` on a continuous variable inside `non_po` fits a 2D
#'   `(time x state)` surface with default `k = c(min(n_unique - 1, 5), min(G, 5))`.
#'   Pass a single integer `s(time, k = 6)` to cap both axes, or a length-2
#'   vector `s(time, k = c(8, 4))` to control `(k_var, k_state)` separately
#'   (`s(time, k = c(1, 3))` is linear in `time` with up to 3 basis functions
#'   across states).
#' * Optional `sp` inside `s(...)` (or `non_po_sp` in `...`) fixes smoothing
#'   parameters for confirmatory analyses; leaving them `NULL` uses automatic
#'   quasi-REML selection.
#'
#' When `formula` contains no `s()` and `non_po` is `NULL`, `engine = "mostr"`
#' runs its standard unpenalized proportional-odds solver with zero extra
#' overhead. Across pure proportional-odds `"mostr"` fits, penalized / `non_po`
#' `"mostr"` fits, and `"bmostr"` fits, `coef()`, `vcov()`, `print()`, and
#' `summary()` all report the baseline cumulative-logit intercepts
#' (`"Intercept"` for 2 states or `"y>=<state>"` for 3 or more states,
#' evaluated at zero `non_po` predictors) followed by location slopes and any
#' `non_po` log-spacing shifts, while fitting and MVN / posterior sampling
#' operate internally on the unconstrained positive log-spacings so thresholds
#' can never cross. See
#' [the splines and non-proportional-odds article](https://scjohannes.github.io/mostr/articles/splines-and-non-proportional-odds.html)
#' for worked examples.
#'
#' ## Standard errors
#'
#' For the `"mostr"`, `"orm"`, and `"vglm"` engines, the covariance matrix of
#' the coefficients stored on the fit gives standard errors that remain valid
#' when the transitions of one patient are correlated. It comes from a sandwich
#' estimator that adds up the contributions of each patient, as identified by
#' `id_var` (cluster-robust standard errors); `type` and `cadjust` set its
#' small-sample corrections. For `"mostr"` fits with `s()` or `non_po`,
#' `vcov(fit)` combines the cluster-robust sandwich with the Bayesian smoothing
#' covariance and adds smoothing-parameter selection uncertainty when
#' `unconditional_vcov = TRUE`. These standard errors are used by
#' `inferences(method = "mvn")` (and by `inferences(method = "delta")` on
#' `"orm"` and `"vglm"` fits). Unconditional variance for `"orm"` and `"vglm"`
#' fits also accounts for which patients were sampled; see [inferences()]. For
#' the `"blrm"` engine, uncertainty comes from the posterior draws.
#'
#' `mostm()` stops when this covariance cannot be computed, for example when
#' the fitting algorithm has not converged or some coefficients grow without
#' bound because a transition never occurs in the data. The `"orm"` engine
#' also needs the logit link (`family = "logistic"`, the default), which the
#' state occupancy functions require as well.
#'
#' ## Random effects
#'
#' A random effect is a shift on the log-odds scale that belongs to one patient
#' and applies at all of that patient's visits. It describes patients who do
#' better or worse throughout than their previous state and covariates predict.
#'
#' Only the Bayesian engines (`"bmostr"` and `"blrm"`) support random effects:
#'
#' * For `engine = "bmostr"`, write lme4-style uncorrelated random-effect terms
#'   directly in `formula`, such as `(1 | center)`, `(1 | id)`, nested
#'   `(1 | center / id)`, `(1 + tx || diagnosis)`, or `(0 + tx | diagnosis)`.
#'   Posterior SOPs, state times, and comparisons use fitted random-effect draws
#'   for observed groups by default (`re_mode = "fitted"`) and integrate out
#'   unseen or nuisance groups via 9-point Gauss-Hermite quadrature
#'   (`re_mode = "marginal"`). See
#'   [the Bayesian bmostr article](https://scjohannes.github.io/mostr/articles/bayesian-bmostr.html).
#' * For `engine = "blrm"`, add `cluster(id)` to the formula for a random
#'   intercept per patient, where `id` is the column that
#'   identifies patients, and attach rms and rmsb with `library()` so that
#'   `cluster()` can be found. Write the term without a package prefix:
#'   [rmsb::blrm()] would fit `rms::cluster(id)` as an ordinary predictor, a
#'   straight-line effect of the ID number, so `mostm()` stops with an error. To
#'   include each patient's estimated random effect in predictions, use
#'   `include_re = TRUE` in [sops()] or [avg_sops()]; see
#'   [the Bayesian blrm article](https://scjohannes.github.io/mostr/articles/bayesian-rmsb-sops.html).
#'   With `cluster()` on another variable, such as `cluster(site)`, each value of
#'   that variable has one random effect, and `include_re = TRUE` gives each
#'   prediction row the random effect of its value of that variable.
#'
#' With `engine = "mostr"`, `"orm"`, or `"vglm"`, `cluster()` and `mix_re()`
#' terms are errors, although [rms::orm()] can fit them from rms version 8.2
#' on. State
#' occupancy probabilities from such a fit would describe only a patient whose
#' random effect is 0, which is not the average over patients. With these
#' engines, the patient-clustered standard errors described under "Standard
#' errors" already allow for correlation between the transitions of one
#' patient. `mix_re()`, which lets the
#' size of the random effect differ between the first follow-up and later visits,
#' is not available for any engine.
#'
#' ## Refits
#'
#' Bootstrap inference (`inferences(method = "bootstrap")` and
#' `method = "fwb"`) and [bootstrap_model_coefs()] refit the model to
#' resampled patients by calling `mostm()` again with the same engine and
#' arguments. The refits use the argument values from the original fit, so
#' changing a variable after fitting does not change the refits.
#'
#' The state occupancy, inference, and diagnostic functions accept only fits
#' made by `mostm()`; a model fitted directly with [rms::orm()],
#' [VGAM::vglm()], or [rmsb::blrm()] lacks the stored data they need.
#'
#' @return The fitted model, with the data needed by the state occupancy and
#'   inference functions attached. The returned object's `call` is the
#'   `mostm()` call. Its class depends on `engine`:
#'   * `"mostr"`: a `mostr_fit` object whose covariance matrix (`vcov(fit)`)
#'     holds the patient-clustered variance.
#'   * `"orm"`: an `orm` object whose covariance matrix (`vcov(fit)`) holds
#'     the patient-clustered variance. For a fit with `penalty`, this is the
#'     sampling variance of the penalized estimates around the values they
#'     estimate; it does not include the bias that the penalty introduces by
#'     shrinking the coefficients.
#'   * `"vglm"`: a `robcov_vglm` object that holds the patient-clustered
#'     variance and the fitted `vglm` object in `$vglm_fit` (see
#'     [robcov_vglm()]).
#'   * `"blrm"`: a `blrm` object with the posterior draws.
#'   * `"bmostr"`: a `bmostr_fit` object with posterior draws, MCMC diagnostics,
#'     and S3 methods (`coef()`, `vcov()`, `predict()`, `summary()`, `print()`).
#'
#' @examples
#' # Daily states of 100 simulated patients over 10 days: 1 is the best state
#' # and 8 is death
#' trajectories <- sim_markov(
#'   "actt2",
#'   n_patients = 100,
#'   times = 1:10,
#'   seed = 1
#' )
#' model_data <- prepare_markov_data(trajectories, absorb = 8)
#'
#' # State 8, death, is absorbing: patients who reach it stay there.
#' fit <- mostm(
#'   ordered(y) ~ yprev + splines::ns(time, 3) + tx,
#'   data = model_data,
#'   id_var = "id",
#'   absorb = "8"
#' )
#'
#' # The same model fitted with VGAM
#' fit_vglm <- mostm(
#'   ordered(y) ~ yprev + splines::ns(time, 3) + tx,
#'   data = model_data,
#'   id_var = "id",
#'   absorb = "8",
#'   engine = "vglm"
#' )
#' # Both engines reach the same maximum of the log-likelihood
#' c(mostr = stats::logLik(fit), vglm = stats::logLik(fit_vglm$vglm_fit))
#'
#' # Probability of each state on day 10 with and without treatment. SOPs are
#' # calculated one day at a time, so request every day up to day 10.
#' sops_by_arm <- avg_sops(
#'   fit,
#'   variables = list(tx = c(0, 1)),
#'   times = 1:10
#' )
#' sops_by_arm[sops_by_arm$time == 10, ]
#'
#' \donttest{
#' if (requireNamespace("rmsb", quietly = TRUE)) {
#'   # A Bayesian model in which the effect of time differs between the state
#'   # thresholds (partial proportional odds), the kind of model that the
#'   # VIOLET preset simulates. Its states are 1 (home), 2 (hospital), 3
#'   # (ventilator or ARDS) and 4 (dead). `ppo = ~time` lets the time effect
#'   # differ between thresholds, and `cppo` sets how: here it grows linearly
#'   # with the state number of the threshold. Stan's sampling takes about a
#'   # minute.
#'   violet <- sim_markov("violet", n_patients = 60, times = 1:10, seed = 1)
#'   violet_data <- prepare_markov_data(violet, absorb = 4)
#'   fit_blrm <- mostm(
#'     ordered(y) ~ yprev + time + tx,
#'     data = violet_data,
#'     id_var = "id",
#'     absorb = "4",
#'     engine = "blrm",
#'     ppo = ~time,
#'     cppo = function(y) as.numeric(y),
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
#'   [inferences()] for confidence intervals, [prepare_markov_data()] for
#'   preparing the data, and [mostr_options] for package options.
#' @export
mostm <- function(
  formula,
  data,
  ...,
  engine = c("mostr", "orm", "vglm", "blrm", "bmostr"),
  non_po = NULL,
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
  cadjust = NULL,
  missing_states = NULL,
  start_states = NULL,
  start_formula = ~1
) {
  start_formula_supplied <- !missing(start_formula)
  model_call <- match.call()
  refit_args <- markov_capture_refit_args(
    model_call,
    environment(),
    names(formals(sys.function())),
    ...
  )
  engine <- match.arg(engine)
  model_call[[1L]] <- quote(mostm)
  model_call$engine <- engine
  dots <- match.call(expand.dots = FALSE)$...
  # Refuse intermittent-missingness and unknown-start features on non-mostr/bmostr
  # engines before loading optional namespaces (`rms`, `rmsb`), so these checks
  # work under `_R_CHECK_DEPENDS_ONLY_` without Suggested packages installed.
  if (!engine %in% c("mostr", "bmostr")) {
    if (identical(missing_states, "average")) {
      mostr_abort(
        "`missing_states = \"average\"` is available only for ",
        "`engine = \"mostr\"` and `engine = \"bmostr\"`, not `engine = \"",
        engine,
        "\"`."
      )
    }
    if (
      !missing(formula) &&
        inherits(formula, "formula") &&
        length(formula) == 3L &&
        markov_is_ocens_call(formula[[2L]])
    ) {
      mostr_abort(
        "A range of states, `Ocens(lower, upper)`, is available only for ",
        "`engine = \"mostr\"` and `engine = \"bmostr\"`, not `engine = \"",
        engine,
        "\"`."
      )
    }
    if (!is.null(start_states)) {
      mostr_abort(
        "`start_states` is available only for `engine = \"mostr\"` and ",
        "`engine = \"bmostr\"`, not `engine = \"",
        engine,
        "\"`."
      )
    }
    if (isTRUE(start_formula_supplied)) {
      mostr_abort(
        "`start_formula` is available only for `engine = \"mostr\"` and ",
        "`engine = \"bmostr\"`, not `engine = \"",
        engine,
        "\"`."
      )
    }
  }
  mostm_check_engine_args(engine, dots, refit_args)

  if (engine == "blrm") {
    if (!missing(type) || !is.null(cadjust)) {
      mostr_abort(
        "`type` and `cadjust` set the patient-clustered standard errors of the ",
        "\"mostr\", \"orm\", and \"vglm\" engines. `engine = \"blrm\"` takes its ",
        "uncertainty from the posterior draws."
      )
    }
    if (!is.null(model_call$weights)) {
      mostr_abort(
        "`weights` is not available for `engine = \"blrm\"`, because ",
        "`rmsb::blrm()` does not accept row weights."
      )
    }
    # `refit_args` holds the evaluated engine arguments, so a `ppo` given as
    # the name of a formula in the caller's frame is already that formula.
    ppo_formula <- refit_args[["ppo"]]
    if (!is.null(ppo_formula) && is.null(refit_args[["cppo"]])) {
      stop_blrm_ppo_without_cppo()
    }
  }
  if (engine == "bmostr") {
    if (!missing(type) || !is.null(cadjust)) {
      mostr_abort(
        "`type` and `cadjust` set the patient-clustered standard errors of the ",
        "\"mostr\", \"orm\", and \"vglm\" engines. `engine = \"bmostr\"` takes its ",
        "uncertainty from the posterior draws."
      )
    }
    if (!is.null(model_call$weights)) {
      mostr_abort(
        "`weights` is not available for `engine = \"bmostr\"`."
      )
    }
  }
  type <- match.arg(type)
  if (missing(data) || !is.data.frame(data)) {
    mostr_abort("`data` must be supplied as a data frame.")
  }
  if (engine == "bmostr") {
    re_parsed_chk <- bmostr_parse_re(formula)
    if (
      length(formula_rhs_calls(formula, "offset")) > 0L ||
        terms_has_offset(stats::terms(re_parsed_chk$fixed_formula, specials = "offset", data = data))
    ) {
      stop_unsupported_offset()
    }
  } else if (terms_has_offset(stats::terms(formula, specials = "offset", data = data))) {
    stop_unsupported_offset()
  }
  if (engine %in% c("orm", "blrm")) {
    mostm_check_inline_factors(formula, engine, time_var)
    mostm_check_data_dependent_bases(formula, engine)
  }
  # The `ppo` design goes through the same `rms::predictrms()` call
  # (`second = TRUE`) as the main formula, so it has the same problems: with
  # `ppo = ~splines::ns(time, 2)`, the `ppo` design matrix of two days' rows
  # differed from the fitted one by up to 0.99.
  if (engine == "blrm" && inherits(ppo_formula, "formula")) {
    mostm_check_inline_factors(
      ppo_formula,
      engine,
      time_var,
      where = "the `ppo` formula"
    )
    mostm_check_data_dependent_bases(
      ppo_formula,
      engine,
      where = "the `ppo` formula"
    )
  }
  mostm_check_random_effects(formula, engine)
  mostm_check_strata(formula, engine)
  mostm_check_smooth_and_nonpo(
    if (engine == "bmostr") re_parsed_chk$fixed_formula else formula,
    non_po,
    engine
  )

  if (missing(id_var) || is.null(id_var)) {
    stop_missing_mostm_id_var()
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
      "visit time; `mostm()` uses it to find each patient's starting row."
    )
  }
  validate_mostm_previous_state_vars(p_var, p2_var, data)
  # The default is checked like a supplied name: the fit records it, and
  # `absorb` is checked against this column.
  if (!p_var %in% names(data)) {
    mostr_abort(
      "The column `p_var = \"",
      p_var,
      "\"` is not in `data`. Set `p_var` to the column that holds each ",
      "patient's previous state (the default is \"yprev\")."
    )
  }
  # Bootstrap refits use only the coefficients, so they skip the duplicate
  # check, the starting rows, and the patient-clustered covariance.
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

  # Which visits have an unobserved state: a missing state, a missing previous
  # state, or a range of states given with `Ocens()`.
  fitted_rows <- mostm_subset_row_index(subset_rows, nrow(data))
  ranges <- mostm_state_ranges(formula, data, engine)
  unobserved <- !is.null(ranges) &&
    markov_has_unobserved_states(ranges, data[[p_var]], fitted_rows)
  missing_states <- mostm_missing_states_method(
    missing_states,
    engine,
    unobserved
  )
  use_paths <- unobserved && identical(missing_states, "average")
  if (use_paths || !is.null(start_states)) {
    mostm_check_path_fit_args(engine, refit_args, p2_var)
  }

  # Bootstrap refits reuse the checked absorbing states and gap column; a
  # resample without a death would otherwise fail the check that `absorb`
  # names states of the response.
  if (!coefficients_only) {
    absorb <- validate_mostm_absorb(
      absorb,
      formula = formula,
      data = data,
      rows = fitted_rows,
      p_var = p_var,
      p2_var = p2_var,
      response = if (isTRUE(ranges$ocens)) markov_exact_states(ranges)
    )
    validate_mostm_gap_var(gap_var, data, id_var, time_var)
  }

  start_spec <- validate_mostm_start_states(
    start_states = start_states,
    start_formula = start_formula,
    start_formula_supplied = start_formula_supplied,
    engine = engine,
    missing_states = missing_states,
    ranges = ranges,
    data = data,
    fitted_rows = fitted_rows,
    absorb = absorb,
    id_var = id_var,
    time_var = time_var,
    p_var = p_var,
    coefficients_only = coefficients_only
  )
  start_info <- if (!is.null(start_spec) && engine != "bmostr") {
    markov_fit_start_weights(
      spec = start_spec,
      data = data,
      fitted_rows = fitted_rows,
      id_var = id_var,
      time_var = time_var,
      p_var = p_var,
      prior_weight_column = prior_weight_column
    )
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
  # The engines never see a range of states directly: mostr reads `Ocens()`
  # itself, and without the path likelihood only the exact states are fitted.
  if (isTRUE(ranges$ocens) && !use_paths) {
    setup <- markov_observed_transition_setup(setup, ranges)
  }
  path <- list(
    id_var = id_var,
    time_var = time_var,
    p_var = p_var,
    absorb = absorb,
    start_states = if (!is.null(start_spec)) start_spec$start_pos,
    start_spec = start_spec,
    start_info = start_info
  )
  use_mostr_nonpo <- engine == "mostr" &&
    (!is.null(non_po) || formula_has_smooth_special(formula))
  if (engine == "orm" && !requireNamespace("rms", quietly = TRUE)) {
    mostr_abort(
      "Package 'rms' is required for `engine = \"orm\"`."
    )
  }
  if (engine == "blrm" && !requireNamespace("rmsb", quietly = TRUE)) {
    mostr_abort(
      "Package 'rmsb' is required for `engine = \"blrm\"`."
    )
  }
  fitted <- if (use_paths) {
    switch(
      engine,
      mostr = if (use_mostr_nonpo) {
        mostm_fit_mostr_nonpo_paths(
          setup,
          ranges = ranges,
          path = path,
          non_po = non_po,
          id_var = id_var,
          ...,
          coefficients_only = coefficients_only
        )
      } else {
        mostm_fit_mostr_paths(
          setup,
          ranges = ranges,
          path = path,
          ...,
          coefficients_only = coefficients_only
        )
      },
      bmostr = mostm_fit_bmostr_paths(
        setup,
        ranges = ranges,
        path = path,
        non_po = non_po,
        p_var = p_var,
        p2_var = p2_var,
        ...
      )
    )
  } else if (engine == "bmostr" && !is.null(start_spec)) {
    mostm_fit_bmostr_paths(
      setup,
      ranges = ranges,
      path = path,
      non_po = non_po,
      p_var = p_var,
      p2_var = p2_var,
      ...
    )
  } else {
    switch(
      engine,
      mostr = if (use_mostr_nonpo) {
        mostm_fit_mostr_nonpo(
          setup,
          non_po = non_po,
          id_var = id_var,
          ...,
          coefficients_only = coefficients_only
        )
      } else {
        mostm_fit_mostr(setup, ..., coefficients_only = coefficients_only)
      },
      orm = mostm_fit_orm(setup, ...),
      vglm = mostm_fit_vglm(setup, ...),
      blrm = mostm_fit_blrm(setup, ...),
      bmostr = mostm_fit_bmostr(
        setup,
        non_po = non_po,
        p_var = p_var,
        p2_var = p2_var,
        ...
      )
    )
  }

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
    fitted_ids = fitted$fitted_ids
  )
  # Bootstrap refits store no starting profiles, so they find no dropped
  # patients and stay silent.
  if (length(stored$dropped_ids)) {
    warn_dropped_patients(stored$dropped_ids, id_var)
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
  final_start_info <- fitted$start_info %||% start_info
  attach_data <- function(model) {
    model <- markov_attach_model_data(
      model,
      data = fit_data,
      id_var = id_var,
      refit_data = stored$refit_data,
      starting_profile_data = stored$starting_profile_data,
      starting_profile_metadata = stored$starting_profile_metadata,
      refit_args = refit_args,
      prior_weight_column = prior_weight_column
    )
    if (!is.null(final_start_info)) {
      attr(model, "markov_start_states") <- final_start_info
    }
    model <- markov_set_settings(model, settings)
    markov_set_engine(model, engine)
  }

  fit <- attach_data(markov_set_model_call(fitted$fit, model_call))
  if (coefficients_only || engine %in% c("blrm", "bmostr")) {
    return(fit)
  }
  # The patient-clustered covariance of orm fits needs the logit link, which
  # every state occupancy function also requires.
  if (engine == "orm" && !identical(fit$family, "logistic")) {
    stop_unsupported_markov_link(fit$family)
  }

  robust <- switch(
    engine,
    mostr = if (markov_is_path_fit(fit)) {
      robcov_mostr_paths(
        fit,
        cluster = fit_data[[id_var]],
        type = type,
        cadjust = cadjust
      )
    } else {
      robcov_mostr(
        fit,
        cluster = fit_data[[id_var]],
        type = type,
        cadjust = cadjust
      )
    },
    orm = robcov_orm(
      fit,
      cluster = fit_data[[id_var]],
      type = type,
      cadjust = cadjust
    ),
    vglm = robcov_vglm(
      fit,
      cluster = fit_data[[id_var]],
      type = type,
      cadjust = cadjust
    )
  )
  attach_data(robust)
}

# The response as a range of states per row (`markov_state_ranges()`), or NULL
# when it can't be read here; the engine then reports the problem itself.
mostm_state_ranges <- function(formula, data, engine) {
  if (length(formula) != 3L) {
    return(NULL)
  }
  ocens <- markov_is_ocens_call(formula[[2L]])
  if (ocens && !engine %in% c("mostr", "bmostr")) {
    mostr_abort(
      "A range of states, `Ocens(lower, upper)`, is available only for ",
      "`engine = \"mostr\"` and `engine = \"bmostr\"`, not `engine = \"",
      engine,
      "\"`."
    )
  }
  if (ocens) {
    return(markov_state_ranges(formula, data, environment(formula)))
  }
  tryCatch(
    markov_state_ranges(formula, data, environment(formula)),
    error = function(e) NULL
  )
}

# How unobserved states are handled. `orm`, `vglm`, and `blrm` can only drop
# incomplete rows (biasing the fit when some states such as death are always
# recorded), so users must explicitly request `missing_states = "drop"` or
# switch to `engine = "mostr"` or `engine = "bmostr"`.
mostm_missing_states_method <- function(missing_states, engine, unobserved) {
  if (!is.null(missing_states)) {
    if (
      !is.character(missing_states) ||
        length(missing_states) != 1L ||
        !missing_states %in% c("average", "drop")
    ) {
      mostr_abort(
        "`missing_states` must be \"average\" or \"drop\"."
      )
    }
  }
  if (!engine %in% c("mostr", "bmostr")) {
    if (identical(missing_states, "average")) {
      mostr_abort(
        "`missing_states = \"average\"` is available only for ",
        "`engine = \"mostr\"` and `engine = \"bmostr\"`, not `engine = \"",
        engine,
        "\"`."
      )
    }
    if (unobserved && is.null(missing_states)) {
      mostr_abort(
        "Some visits have a missing state or a missing previous state. ",
        "`engine = \"",
        engine,
        "\"` can only leave these rows out, which biases ",
        "the fit when some states are always recorded: if a death is always ",
        "known but other states are sometimes missing, deaths are ",
        "over-represented among the fitted rows. Use `engine = \"mostr\"` or ",
        "`engine = \"bmostr\"`, which sum over the states the patient can ",
        "have been in, or set `missing_states = \"drop\"` to leave the ",
        "rows out."
      )
    }
    return("drop")
  }
  missing_states %||% "average"
}

# Patients with no row left in the fit are silently absent from every result
# otherwise, and a user who expects them in the standardised cohort would not
# know. `$ids` holds every ID; the message shows at most ten.
warn_dropped_patients <- function(ids, id_var, limit = 10L) {
  n <- length(ids)
  shown <- paste(utils::head(ids, limit), collapse = ", ")
  if (n > limit) {
    shown <- paste0(shown, " and ", n - limit, " more")
  }
  several <- n > 1L
  warning(warningCondition(
    paste0(
      n,
      if (several) " patients have" else " patient has",
      " a missing value in a model variable on every row, so ",
      if (several) "they are" else "the patient is",
      " not part of the fit (`",
      id_var,
      "`: ",
      shown,
      "). ",
      if (several) "They are" else "The patient is",
      " left out of predictions from the stored starting rows and out of ",
      "bootstrap resamples."
    ),
    ids = ids,
    class = "mostr_warning_dropped_patients",
    call = NULL
  ))
}

mostm_fit_orm <- function(setup, ...) {
  formula <- setup$formula
  data <- setup$data
  subset_rows <- setup$subset_rows
  fit_call <- quote(rms::orm(
    formula = formula,
    data = data,
    ...,
    x = TRUE,
    y = TRUE
  ))
  if (!is.null(setup$prior_weight_column)) {
    fit_call$weights <- as.name(setup$prior_weight_column)
  }
  if (!is.null(subset_rows)) {
    fit_call$subset <- quote(subset_rows)
  }
  # With weights, rms::orm() warns that its own bootstrap ignores them; see
  # suppress_orm_weights_warning() for why mostr hides that one warning.
  fit <- suppress_orm_weights_warning(eval(fit_call))
  # When its fitting algorithm fails, rms::orm() returns an object that holds
  # only `fail = TRUE` instead of stopping.
  if (isTRUE(fit$fail)) {
    stop_failed_orm_fit()
  }

  fit_frame <- markov_rms_model_frame(
    formula,
    data,
    setup$dots,
    subset = subset_rows,
    weight_column = setup$prior_weight_column,
    eval_env = setup$eval_env
  )
  list(fit = fit, fit_data = markov_align_model_data(data, fit_frame))
}

mostm_fit_blrm <- function(setup, ...) {
  formula <- setup$formula
  data <- setup$data
  subset_rows <- setup$subset_rows
  fit_call <- quote(rmsb::blrm(
    formula = formula,
    data = data,
    ...,
    x = TRUE,
    y = TRUE
  ))
  if (!is.null(subset_rows)) {
    fit_call$subset <- quote(subset_rows)
  }
  fit <- eval(fit_call)

  fit_frame <- markov_rms_model_frame(
    formula,
    data,
    setup$dots,
    subset = subset_rows,
    eval_env = setup$eval_env
  )
  list(fit = fit, fit_data = markov_align_model_data(data, fit_frame))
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
    mostr = c(
      "maxit",
      "eps",
      "gradtol",
      "abstol",
      "minstepsize",
      "maxetastep",
      "scale",
      "initial",
      "penalty",
      "penalty.matrix",
      "var.penalty",
      "normwt",
      "na.action",
      "linear.predictors",
      "non_po_sp",
      "quasi_reml",
      "unconditional_vcov",
      "max_outer",
      "reml_tol"
    ),
    orm = if (requireNamespace("rms", quietly = TRUE)) {
      c(names(formals(rms::orm)), names(formals(rms::orm.fit)))
    },
    # `form2` is listed although mostm_fit_vglm() no longer takes it, so
    # that mostm_check_vglm_xij() refuses it with its reason instead of the
    # generic "Not an argument" error. `xij` comes from VGAM::vglm.control().
    vglm = c(
      names(formals(mostm_fit_vglm)),
      "form2",
      names(formals(VGAM::vglm.control)),
      names(formals(vglm_categorical_control()))
    ),
    blrm = if (requireNamespace("rmsb", quietly = TRUE)) {
      names(formals(rmsb::blrm))
    },
    bmostr = c(
      "prior",
      "sample_prior",
      "chains",
      "iter_warmup",
      "iter_sampling",
      "parallel_chains",
      "seed",
      "adapt_delta",
      "max_treedepth",
      "refresh",
      "compress"
    )
  )
  if (is.null(args)) {
    return(NULL)
  }
  setdiff(unique(args), c(mostm_fixed_args(), "..."))
}

# VGAM adds the control settings of categorical families, such as
# VGAM::cumulative(), to those of VGAM::vglm.control().
vglm_categorical_control <- function() {
  tryCatch(
    utils::getFromNamespace("vglm.VGAMcategorical.control", "VGAM"),
    error = function(e) function() NULL
  )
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

  # rmsb::blrm() passes other arguments on to the Stan optimizer, so only
  # arguments that belong to another engine are rejected there. Avoid querying
  # `mostm_engine_args()` when no `...` arguments were supplied so refused
  # calls on `orm`/`blrm` never load Suggested namespaces (`rms`, `rmsb`).
  others <- setdiff(markov_engines(), engine)
  rejected <- character(0)
  if (length(supplied)) {
    eng_args <- mostm_engine_args(engine)
    if (is.null(eng_args)) {
      pkg <- if (engine == "orm") "rms" else "rmsb"
      mostr_abort(
        "Package '",
        pkg,
        "' is required for `engine = \"",
        engine,
        "\"`."
      )
    }
    rejected <- setdiff(supplied, eng_args)
  }
  if (length(rejected)) {
    other_args <- lapply(others, mostm_engine_args)
    if (engine == "blrm") {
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
    engine == "orm" &&
      !is.null(values$family) &&
      !is.character(values$family)
  ) {
    mostr_abort(
      "For `engine = \"orm\"`, `family` names the link function of ",
      "`rms::orm()`, such as \"logistic\". VGAM family objects apply to ",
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

# Without `cppo`, rmsb::blrm() fits a separate `ppo` effect at every cut-point
# (unconstrained partial proportional odds). The prediction code of mostr
# scales one effect by the `cppo` scores, so it cannot use such a fit; refusing
# here saves the user the Stan sampling.
stop_blrm_ppo_without_cppo <- function() {
  mostr_abort(
    "For `engine = \"blrm\"`, give `cppo` with `ppo`. mostr predicts only from ",
    "constrained partial proportional-odds `blrm` fits, in which the `ppo` ",
    "effects change across the cut-points between states as `cppo` says. ",
    "For example, `cppo = function(y) as.numeric(y)` makes them change ",
    "linearly across the cut-points. Without `cppo`, `rmsb::blrm()` fits a ",
    "separate effect at every cut-point, which `sops()` and the other state ",
    "occupancy functions can't use."
  )
}

# rms::orm() and rmsb::blrm() name the design matrix columns of a factor after
# the variable (`x=2`), but stats::model.matrix() names those of a variable
# converted inside the formula after the call (`factor(x)2`). rms then fails
# with "subscript out of bounds", so mostm() rejects such terms before fitting.
mostm_check_inline_factors <- function(
  formula,
  engine,
  time_var,
  where = "the formula"
) {
  calls <- formula_inline_factor_calls(formula)
  if (!length(calls)) {
    return(invisible(NULL))
  }
  labels <- unique(vapply(calls, deparse1, character(1)))
  several <- length(labels) > 1L
  fitter <- switch(engine, orm = "`rms::orm()`", blrm = "`rmsb::blrm()`")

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
# `rmsb::blrm()` keep only the formula, so mostr's orm design matrices and
# `rms::predictrms()` evaluate these terms again on the prediction rows and
# get another basis, without any error. Measured on 2026-11-13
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
  fitter <- switch(engine, orm = "`rms::orm()`", blrm = "`rmsb::blrm()`")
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
# message. VGAM::vglm() and rmsb::blrm() would fit these terms as ordinary
# predictors, except that rmsb::blrm() recognizes a bare `cluster(id)` as a
# random intercept. mostm() therefore rejects them before fitting. The variable
# in a bare `cluster()` need not be the patient ID: predictions look up random
# intercepts by that variable (`blrm_cluster_var()`).
mostm_check_random_effects <- function(formula, engine) {
  if (engine != "bmostr" && bmostr_formula_has_re_bars(formula)) {
    mostr_abort(
      "Random-effect bar terms such as `(1 | g)` are only supported for ",
      "`engine = \"bmostr\"`. Switch to `engine = \"bmostr\"`",
      if (engine == "blrm") ", or use `cluster(g)` for `engine = \"blrm\"`" else "",
      "."
    )
  }
  calls <- formula_rhs_calls(formula, c("cluster", "mix_re"))
  if (engine == "blrm") {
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

  if (engine == "bmostr") {
    mostr_abort(
      "`engine = \"bmostr\"` uses lme4-style random-effect syntax instead of ",
      formatted,
      ". Write `(1 | g)` for a random intercept, `(1 | g1 / g2)` for nested ",
      "random intercepts, or `(1 + x || g)` for uncorrelated random intercepts ",
      "and slopes."
    )
  }

  if (engine == "blrm") {
    mostr_abort(
      "`rmsb::blrm()` would fit ",
      formatted,
      if (several) {
        " as ordinary predictors rather than random effects. "
      } else {
        " as an ordinary predictor rather than a random effect. "
      },
      "For a random intercept for each patient, write `cluster(id)` without ",
      "a package prefix and attach rms and rmsb with `library()`. Other ",
      "random-effect terms, such as `mix_re()`, are not available."
    )
  }

  mostr_abort(
    "`engine = \"",
    engine,
    "\"` does not support random effects, so remove ",
    formatted,
    " from the formula. ",
    if (engine == "orm") {
      paste0(
        "State occupancy probabilities from such a fit would describe only a ",
        "patient whose random effect is 0, which is not the average over ",
        "patients. "
      )
    } else if (engine == "mostr") {
      paste0(
        "The native `mostr` engine fits marginal proportional-odds models ",
        "without random effects. "
      )
    } else if (several) {
      "`VGAM::vglm()` would fit such terms as ordinary predictors. "
    } else {
      "`VGAM::vglm()` would fit such a term as an ordinary predictor. "
    },
    "`id_var` already gives standard errors that allow for correlation ",
    "between the transitions of one patient. For a random intercept for each ",
    "patient, use `engine = \"blrm\"` with `cluster(id)` in the formula."
  )
}

# `strat()` gives each stratum of a Cox model (`rms::cph()`) its own baseline
# hazard; it has no meaning for the ordinal models mostm() fits, and none of
# the engines refuses it (issue #59). Measured on 91facf9: `rms::orm()` and
# `rmsb::blrm()` fit `strat(g)` with `g` left out of the model and no warning,
# and their `sops()` then fails for `rms::strat(g)`; `VGAM::vglm()` fits `g`
# as an ordinary predictor named `strat(g)b`. mostm() therefore rejects these
# terms before fitting, for every engine. Only calls count, so a column named
# `strat` is still an ordinary predictor.
mostm_check_strata <- function(formula, engine) {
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
    mostr = "`mostm(engine = \"mostr\")`",
    bmostr = "`mostm(engine = \"bmostr\")`",
    orm = "`rms::orm()`",
    vglm = "`VGAM::vglm()`",
    blrm = "`rmsb::blrm()`"
  )
  consequence <- if (engine %in% c("mostr", "bmostr")) {
    " does not support Cox stratification terms. "
  } else if (engine == "vglm" && several) {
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
    mostr = paste0(
      "use `non_po = ~ ", variable, "`."
    ),
    bmostr = paste0(
      "use `non_po = ~ ", variable, "`."
    ),
    orm = paste0(
      "use `engine = \"vglm\"` with `family = VGAM::cumulative(reverse = ",
      "TRUE, parallel = FALSE ~ ", variable, ")` or `engine = \"blrm\"` with ",
      "`ppo = ~", variable, "`."
    ),
    vglm = paste0(
      "use `family = VGAM::cumulative(reverse = TRUE, parallel = FALSE ~ ",
      variable, ")`."
    ),
    blrm = paste0("use `ppo = ~", variable, "`.")
  )
  mostr_abort(
    format_sop_visit_list(paste0("`", labels, "`")),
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

# Calls on the right-hand side of `formula` that convert a variable to a
# factor, such as `factor(time)` or `base::as.ordered(tx)`, wherever they
# appear, including inside interactions and other calls. The response, often
# `ordered(y)`, is not searched.
formula_inline_factor_calls <- function(formula) {
  formula_rhs_calls(formula, c("factor", "as.factor", "ordered", "as.ordered"))
}

# Calls to `functions`, with or without a package prefix, on the right-hand side
# of `formula`, wherever they appear. A matching call is not searched further.
formula_rhs_calls <- function(formula, functions) {
  find_calls <- function(expr) {
    fun <- expr[[1L]]
    if (
      is.call(fun) &&
        length(fun) == 3L &&
        is.name(fun[[1L]]) &&
        as.character(fun[[1L]]) %in% c("::", ":::")
    ) {
      fun <- fun[[3L]]
    }
    if (is.name(fun) && as.character(fun) %in% functions) {
      return(list(expr))
    }
    args <- Filter(is.call, as.list(expr)[-1L])
    unlist(lapply(args, find_calls), recursive = FALSE)
  }
  rhs <- formula[[length(formula)]]
  if (!is.call(rhs)) {
    return(list())
  }
  find_calls(rhs)
}

markov_set_model_call <- function(model, call) {
  if (isS4(model)) {
    methods::slot(model, "call") <- call
  } else {
    model$call <- call
  }
  model
}
