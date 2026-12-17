#' mostr: Markov Ordinal State Transition Models
#'
#' @description
#' mostr analyses outcomes recorded repeatedly on an ordered scale, such as a
#' participant's daily health state from "at home" to "dead". It fits a
#' *transition model*, an ordinal regression of each day's state on the
#' previous day's state, time, treatment and other covariates, and turns the
#' fitted model into quantities that are easy to report:
#'
#' * **state occupancy probabilities (SOPs)**: the probability of being in each
#'   state on each day;
#' * **expected time in a state**: for example, the expected number of days at
#'   home during follow-up;
#' * **treatment comparisons** of either, as differences or ratios, with
#'   confidence intervals.
#'
#' The sections below list every function by what you want to do. For a worked
#' example, start with `vignette("mostr")`.
#'
#' @section Prepare data and fit a model:
#' The data have one row per participant and visit, with the participant ID (`id`),
#' the visit time (`time`), the current state (`y`), the state at the previous
#' visit (`yprev`) and covariates such as treatment (`tx`).
#'
#' * [prepare_markov_data()] removes the rows after a participant has entered an
#'   absorbing state such as death, and converts `y` and `yprev` to factors.
#' * [mostm()] fits the transition model. `engine = "orm"` (the default) uses
#'   [rms::orm()], `engine = "vglm"` uses [VGAM::vglm()], and
#'   `engine = "borm"` fits a Bayesian model with `rmsb::borm()`. All three
#'   engines support partial proportional-odds models (`yde`/`ytrans` for
#'   `"orm"` and `"borm"`, `parallel`/`constraints` for `"vglm"`). It returns a
#'   `mostm` object supporting standard
#'   [stats::coef()], [stats::vcov()], [summary()], [print()],
#'   [stats::logLik()], and [stats::formula()] methods. The functions for
#'   probabilities, times, comparisons, confidence intervals and model checks
#'   need a fit made by [mostm()], because it stores the participant data they use.
#'
#' @section Estimate state occupancy probabilities:
#' All of these take `times`, the consecutive visits to predict (for example
#' `times = 1:28`). The absorbing states, such as death, are given to
#' [mostm()] with `absorb`.
#'
#' * [avg_sops()] averages the SOPs over the participants. With
#'   `variables = list(tx = c(0, 1))` it gives the SOPs if every participant had
#'   received control, and if every participant had received treatment.
#' * [sops()] gives the SOPs of each participant, or of each row of `newdata`.
#' * [interpolate_sops()] moves SOPs estimated at scheduled visits, such as
#'   days 3, 7 and 14, onto a scale of elapsed days.
#' * [soprob_markov()] is the low-level calculation behind [sops()]: it
#'   returns the SOPs as an array with one dimension each for participant, time
#'   and state.
#'
#' @section Estimate time spent in states:
#' * [avg_state_time()] gives the expected total time in each state, or in a
#'   set of states given by `state_sets`, averaged over participants.
#' * [state_time()] gives the same for each participant.
#'
#' @section Compare treatments:
#' * [avg_comparisons()] compares two or more values of one variable, usually
#'   treatment, averaged over participants. `estimand = "sop"` compares SOPs on each
#'   day, `estimand = "time_in_state"` compares the expected time in states,
#'   and `estimand = "time_benefit"` estimates how much longer participants spend in
#'   better states under one value than under the other. `comparison` chooses a
#'   difference or a ratio.
#' * [comparisons()] gives the same comparisons for each participant.
#'
#' @section Add confidence intervals:
#' [inferences()] adds standard errors, confidence intervals and, for
#' comparisons, tests to any result above. Its `method` argument chooses how:
#'
#' * `method = "mvn"` (the default) draws coefficient vectors from a
#'   multivariate normal distribution and recalculates the result for each
#'   draw. It works for every frequentist model, including partial
#'   proportional-odds and second-order models, and reflects uncertainty in the
#'   estimated model coefficients while treating the participants' starting
#'   states and covariates as given (conditional variance).
#' * `method = "delta"` calculates the intervals from formulas, without random
#'   draws, so it is fast and gives the same result every time. It works for
#'   first-order, full proportional-odds models fitted with the `"orm"` or
#'   `"vglm"` engine. Its `vcov` argument chooses **conditional variance**
#'   (`vcov = "conditional"`) or **unconditional variance**
#'   (`vcov = "unconditional"`, the default for averages). See
#'   [the analytical confidence intervals article](https://scjohannes.github.io/mostr/articles/analytical-confidence-intervals.html).
#' * `method = "bootstrap"` refits the model to participants resampled with
#'   replacement, and `method = "fwb"` (fractional weighted bootstrap) refits
#'   it with a random positive weight for every participant. When `newdata` is
#'   omitted, these also account for which participants were sampled
#'   (unconditional variance). See
#'   [the article comparing MVN simulation and the bootstrap](https://scjohannes.github.io/mostr/articles/mvn-vs-bootstrap-orm-sops.html) and
#'   [the fractional weighted bootstrap article](https://scjohannes.github.io/mostr/articles/fractional-weighted-bootstrap-sops.html).
#'
#' Results from `engine = "borm"` already contain posterior intervals and need
#' no [inferences()] step; see [the Bayesian article](https://scjohannes.github.io/mostr/articles/bayesian-rmsb-sops.html).
#'
#' After [inferences()]:
#'
#' * [get_draws()] returns the individual simulation or bootstrap draws, for
#'   summaries of your own.
#' * [mostr_options] describes the options that limit memory use in large
#'   calculations.
#'
#' @section Plot results:
#' * [plot_sops()] plots SOPs over time, as lines or stacked bars, from
#'   observed trajectories or from [sops()] or [avg_sops()] results.
#' * [plot_comparisons()] plots [avg_comparisons()] results, or the
#'   [comparisons()] of one participant.
#' * [plot_time()] plots [avg_state_time()] results as stacked bars of the
#'   time spent in each state, or as points with confidence intervals.
#' * [plot_lp_difference()] shows, for one participant profile, how the variable
#'   in `variables` (usually treatment) shifts the model's linear predictor
#'   (the log odds of a worse state) at each time, separately for each
#'   previous state.
#'
#' @section Check the model against the data:
#' Each of these functions accepts either the observed trajectories or a fit
#' from [mostm()], so you can draw the same summary from both and compare them.
#'
#' * [plot_transitions()] shows the proportion of participants moving from each
#'   state to each other state on selected days.
#' * [plot_correlation()] shows the rank correlation between participants' states
#'   on every pair of days.
#' * [plot_variogram()] plots these correlations against the number of days
#'   between the two days.
#'
#' @section Simulate data:
#' * [sim_markov()] simulates daily ordinal trajectories from a transition
#'   model, either from a model of a published trial (the presets
#'   [actt1_preset], [actt2_preset] and [violet_preset]) or from a model you
#'   describe.
#'
#' @useDynLib mostr, .registration = TRUE
"_PACKAGE"
