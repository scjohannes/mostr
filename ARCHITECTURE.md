# mostr architecture

## Scope

`mostr` models longitudinal ordinal outcomes using discrete-time Markov
transitions. It retains first- and second-order prediction, absorbing states,
model diagnostics, and uncertainty for state occupancy and treatment contrasts.
It derives from markov.misc while preserving authorship and GPL (>= 2) licensing.
Non-Markov data generators, endpoint analyses, and repeated simulation-study
orchestration are outside this package. Coefficient draws and patient bootstrap
refits remain part of inference for a single fitted model.

## Package website

`_pkgdown.yml` groups the function reference and vignette articles and configures
the navigation for https://scjohannes.github.io/mostr/. pkgdown builds the homepage
from `README.md`, the reference from `man/`, articles from `vignettes/`, and release
notes from `NEWS.md`. Generated files in `docs/` are ignored by Git and excluded
from the R package build.
The template selects MathJax so the TeX emitted for reference-page equations is
rendered, along with equations in vignette articles. The website workflow checks
that every reference page containing equations loads the renderer.

`.github/workflows/pkgdown.yaml` builds the site with R 4.6.2 on pull requests,
pushes to `main`, and manual runs. Only pushes and manual runs publish, using the
GitHub Pages artifact and deployment actions. In repository Settings > Pages,
the source must be set to GitHub Actions. pkgdown publishes every top-level `.md`
file and has no option to skip one, so the workflow deletes `AGENTS.md` and
`ARCHITECTURE.md` from its checkout before building and then checks that neither
page was built. Local previews use `pkgdown::build_site()` with Pandoc available;
this executes the vignette articles, and it does render those two developer notes
into the ignored `docs/` folder.

User documentation is organised by task. `?mostr` (`R/mostr-package.R`) lists
every exported function under what a user wants to do, so a new export needs an
entry there and in a `_pkgdown.yml` reference section; every reference section
has a `desc:`. `vignettes/mostr.Rmd` is the only vignette shipped with the
package and the "Get started" article: one small `sim_markov()` to `mostm()`
to `avg_sops()`, `avg_comparisons()` and `inferences(method = "delta")`
example that knits in a few seconds, because CRAN rebuilds vignettes, followed
by links to the other articles by question. Every other article lives in
`vignettes/articles/`, which is in `.Rbuildignore`: pkgdown builds them for the
website, and neither the package tarball nor CRAN sees them. Rebuilding the
nine longer analyses took about 7 minutes in an `R CMD check --as-cran` run,
more than CRAN's 10-minute budget allows once installation, examples and tests
are added. Because these articles are not installed, `vignette("name")` cannot
open them: help pages, the README, the shipped vignette and error messages link
to their website URLs, and the articles link to each other with relative links
such as `full-po-sops.html` (pkgdown puts all articles in one `articles/`
folder). The articles source `../_setup.R` and are listed in `_pkgdown.yml` as
`articles/<name>`; the articles index and navbar menu group them by question
rather than model type. Packages that only these articles use belong in
`Config/Needs/website` in `DESCRIPTION`, not in Suggests.
`vignettes/articles/faq.Rmd` runs small examples so its error and warning
messages are the package's current ones. `README.md` is rendered from `README.Rmd` with
`devtools::build_readme()`, which writes its figures to `man/figures/README-*`.

Every exported function's help page has examples that run in `R CMD check`
(issue #26). Each example is self-contained: it simulates
`sim_markov("actt2", n_patients = 200, times = 1:14, seed = 1)`, prepares it
with `prepare_markov_data(absorb = 8)`, fits `mostm()` with the default
`"mostr"` engine and `splines::ns(time, 3)`, and then calls the function.
Examples that call `rms::orm()` directly are guarded with
`@examplesIf rlang::is_installed("rms")`. There is no shared example fit in `data/`
or in an internal helper. vglm examples use 100 patients over 10 days because
the vglm robust covariance dominates their time. Simulation intervals use 20
draws; refitting bootstraps and the `blrm` fit in `?mostm` are in
`\donttest{}`, which `R CMD check --as-cran` also runs. `dev/decisions.md`
(2026-11-16) gives the sizes, timings and rejected options.

`man/figures/logo.png` supplies the README and pkgdown logo. The vignette and all
articles source `vignettes/_setup.R`, which keeps code and figures visible and wraps text output
longer than ten lines in native HTML `details` elements. Non-HTML output retains
the usual knitr formatting. The website workflow sets
`MOSTR_RUN_BAYESIAN_VIGNETTE=true` to execute the Bayesian model and its posterior
predictions; set the same variable for a complete local website build. Routine
package vignette builds retain the existing opt-in for this longer calculation.
Vignette transition heatmaps use up to sixteen evenly spaced visits in grids of
at most four rows and four columns. Observed, fitted, and difference plots share
the same visits, with tile labels omitted for readability.
Correlation diagnostics share `method = c("spearman", "pearson")`, defaulting to
Spearman. Observed trajectories use pairwise-complete ranks with average ties.
In `R/diagnostic-correlation.R`, model calculations assign each state's
mid-distribution score (cumulative probability minus half its probability)
from the stratum's profile-averaged marginal distribution at each time.
The existing first- and second-order cross-moment recursions accept different
scores at the two times; Pearson retains category-position scores. Posterior
ranks and correlations are calculated within each draw before averaging.
Vignette correlation heatmaps omit tile labels. `plot_correlation_heatmap()`
chooses a 0-1 fill scale for nonnegative finite correlations and -1 to 1 when
negative values occur or no finite values are available; explicit `fill_limits`
override this choice for both observed and model-based plots.
The model side of `plot_transitions()` and `plot_correlation()` comes from
`markov_transition_trace()` in `R/diagnostic-trace.R`. Starting profiles with
an unknown starting state (fits with `start_states`) are traced from each
starting state and mixed at the first visit by `trace_mix_start_states()`,
with the weights `sops()` uses: updated by the follow-up for the stored
cohort, the starting-state model alone for supplied `newdata` and for
`bmostr` fits with random effects. Later first-order kernels do not depend on
the starting state, so this mixing is exact for the correlations too; a
second-order fit with an unknown starting state is refused. For a `bmostr`
fit with random effects, `plot_transition_model_setup()` repeats every row
once per fixed value of the effect (`trace_expand_re_nodes()`, 15 equal-weight
values, `options(mostr.plot_re_nodes)`), the trace predicts each row given its
value (`trace_predict_bmostr_at_re_nodes()`), and the summaries average over
rows, so the effect stays fixed along a trajectory and is integrated out per
trajectory, as in `avg_sops(re_mode = "marginal")`. Chaining kernels that
each integrate the effect out had redrawn it at every visit. Fewer draws go
into each chunk, and `plot_model_trace_summaries()` divides the transition
counts and totals by the number of copies.
Strata for `facet_var` come from `plot_facet_groups()` and
`plot_group_subset()` in `R/diagnostic-data.R`; a missing value is its own
stratum, so the row selection is always `TRUE` or `FALSE` (#52). Observed
correlations score states with `plot_state_scores()`: `y_levels` positions,
factor codes, or integer values, falling back to text order only when a
recorded state is not an integer. Empirical `plot_sops()` lines come from
`plot_sops_empirical_summary()` in `R/viz-sops.R`, which adds a zero count
for every observed state at each time, facet and linetype combination present
in the data before computing proportions.
The proportional-odds vignette (`full-po-sops`) documents the ACTT-2 population, NIAID eight-point
health-state scale, and data-access acknowledgment; its 400-patient, 28-day
description matches the simulation code.
Its plot chunks have descriptive names so inserting or renaming other chunks
cannot reuse a previous diagnostic's image URL for a different plot.

## Data flow

```mermaid
flowchart TD
    A[Longitudinal ordinal data] --> B[prepare_markov_data]
    G[sim_markov] --> B
    B --> C["mostm: engine mostr, bmostr, orm, vglm, or blrm"]
    C --> D[sops, state_time, comparisons and their avg_ partners]
    D --> E[inferences]
    E --> F[Plots / time_in_state / vcov]
    C --> H[Transition and correlation diagnostics]
```

## Components and contracts

| Component | Source | Main symbols and role |
|---|---|---|
| Data generation | `R/simulate-markov.R`, `R/simulate-native.R`, `R/sysdata.rda` | `sim_markov` (one exported generator: `preset = "actt1"`, `"actt2"`, `"violet"`, or `NULL` for a user model), help topics `actt1_preset`, `actt2_preset`, `violet_preset`; internal VIOLET patient table `violet_baseline`; previous-state conditional categorical sampling |
| Data preparation | `R/markov-data.R`, `R/markov-model-data.R` | `prepare_markov_data` (drops rows after the required `absorb` states; state columns named by `y_var`, `p_var`); store fitted patient profiles and refit data |
| Model fitting | `R/mostm.R`, `R/mostr-fit.R`, `R/mostr-splines-nonpo.R`, `R/missing-states-plan.R`, `R/missing-states-fit.R`, `R/missing-states-start.R`, `R/bmostr-priors.R`, `R/bmostr-fit.R`, `R/bmostr-bayesplot.R`, `R/bmostr-ppc.R`, `R/mostr-bootstrap-fast.R`, `R/markov-model-data.R`, `R/vglm_helpers.R`, `R/robcov_orm.R`, `R/robcov_vglm.R`, `src/mostr_solver.cpp`, `src/mostr_nonpo.cpp`, `src/mostr_pipeline.cpp`, `src/mostr_boot_batch.cpp`, `src/mostr_path_likelihood.h`, `src/paths.cpp` | `mostm` (the one exported fitter; `engine = "mostr"` default, `"bmostr"`, `"orm"`, `"vglm"`, or `"blrm"`), `default_priors`, `posterior_predict`; native zero-`rms` `"mostr"` engine (`mostr_fit`) with `s()` splines, `non_po` log-spacings, intermittent missingness / `Ocens()` / auto-REML `start_states` path kernels, and compiled C++ Schur-complement/REML/bootstrap kernels; optional `stanli`-backed `"bmostr"` Bayesian engine (`bmostr_fit`) with lme4-style uncorrelated random effects, Dirichlet baseline simplex priors, mega-vectorized A3 pure-Stan hybrid HMM with joint Bayesian `start_formula`, C++ posterior SOPs, forward-simulated `posterior_predict()`, and `posterior`/`bayesplot` S3 methods; pure `rms::orm()` for `engine = "orm"` (`Suggests`); stored data and `markov_engine` provenance |
| Unobserved states | `R/missing-states-plan.R`, `R/missing-states-fit.R`, `R/missing-states-start.R`, `R/bmostr-fit.R`, `src/mostr_path_likelihood.h`, `src/paths.cpp`, `src/mostr_nonpo.cpp`, `src/sops_fast.cpp` | AST-level `Ocens(lo, hi)` state-range parsing (`markov_state_ranges`, `markov_path_layout`, `markov_path_plan_design`); C++ path-likelihood & REML kernels (`cpp_path_loglik`, `cpp_mostr_path_fit`, `cpp_mostr_nonpo_path_eval`, `cpp_mostr_nonpo_path_fit`, `cpp_path_start_weights_batch`); zero-`rms` auto-REML `start_formula` (`markov_fit_start_weights`); `bmostr` mega-vectorized A3 pure-Stan hybrid HMM (`bmostr_build_a3_plan`, `bmostr_build_stan_path_model_spec`, `mostm_fit_bmostr_paths`) with joint Bayesian `start_formula`; zero-expansion `t = 0` `p0_weights` in `cpp_run_sop_nonpo_batch` and `cpp_run_sop_factorized_batch` |
| Settings | `R/markov-settings.R` | `markov_settings` (validating constructor), `markov_model_settings` (a fit's settings), `resolve_markov_settings` (a public call's settings), `markov_result_settings` (a result's settings); see "Settings" below |
| Prediction API | `R/sops-api.R`, `R/sops-avg-time.R`, `R/sops-state-time.R`, `R/sops-comparisons.R`, `R/sops-comparisons-individual.R`, `R/sops-times.R` | `sops`/`avg_sops`, `state_time`/`avg_state_time`, `comparisons`/`avg_comparisons`; probabilities, total time in states, and treatment contrasts for each profile, or averaged; `warn_skipped_sop_visits` checks requested `times` against the fitted visits |
| Recursion | `R/sops-dispatch.R`, `R/sops-factorized.R`, `R/sops-engine.R`, `R/sops-native.R`, `R/sops-crossed-thresholds.R`, `src/sops.cpp`, `src/sops_fast.cpp` | Native factorized propagation (with bit-exact profile deduplication, additive-arm shared exponentials, `splines::ns()`/`rms::rcs()` shifted-knot updates, and OpenMP batching for `mostr_fit`, `orm`, and `vglm`), stacked native execution plan, and R engine for `blrm` and oversized designs; first- and second-order histories; errors for crossed thresholds; global `options(mostr.fast_path = FALSE)` opt-out |
| Analytical inference | `R/sops-delta-core.R`, `R/sops-delta-unconditional.R`, `R/sops-delta-inference.R`, `R/sops-delta-comparisons-individual.R` | Native derivative recursion, coefficient uncertainty, and patient sampling contributions |
| Draw and bootstrap inference | `R/sops-inference.R`, `R/sops-mvn-fast.R`, `R/sops-inference-draws.R`, `R/sops-draws.R`, `R/sops-bootstrap-inference.R`, `R/sops-bootstrap-batch.R`, `R/bootstrap_helpers.R`, `R/bootstrap-coefs.R`, `R/mostr-options.R`, `R/sops-comparisons-individual-inference.R` | `inferences`, `bootstrap_model_coefs`; compiled factorized MVN batching (`mostr_fit`, `orm`, `vglm`), C++ draw-matrix CI reduction (`cpp_summarize_draw_matrix`), batched C++ multi-draw `"mostr"` bootstrap/FWB refitting and SOP prediction, posterior draws, and centralized single-thread default (`R/mostr-options.R`) |
| Summaries | `R/sops-time-in-state.R`, `R/sops-interpolate.R`, `R/sops-delta-accessors.R` | `time_in_state`, `interpolate_sops`, `vcov`; integration, visit-time mapping, covariance subsets |
| Errors | `R/mostr-abort.R` | `mostr_abort` raises every package error with class `mostr_error`; `mostr_error_call` picks the exported function shown in the error |
| Diagnostics and plots | `R/diagnostic-*.R`, `R/viz-*.R` | Occupancy, average time in states (`plot_time`: stacked bars require non-overlapping state sets read from `time_args`), contrasts, transitions, correlation, variograms, and linear predictor comparisons (`plot_lp_difference`: previous states from `markov_fitted_previous_states()`, the rule SOP prediction applies, so a state never seen as a previous state, such as an absorbing one, is left out by default and refused when requested) |

Longitudinal rows use `id`, `time`, `y`, `yprev`, and covariates such as `tx`.
`mostm()` preserves the patient starting profiles used when `newdata` is omitted.
Second-order workflows additionally carry `ypprev` or the configured second lag.
The `markov_sops`, `markov_avg_sops`, `markov_state_time`,
`markov_avg_state_time`, `markov_comparisons`, and `markov_avg_comparisons` S3
classes describe result semantics. Package-qualified
calls, native registration symbols, and package options use `mostr`.

Exported functions give one concept one argument name (#12): `model` for a
fitted model (`x` only where a function also takes results or observed data),
`newdata` for prediction profiles, `absorb` for absorbing states (required in
`prepare_markov_data()`, which has no data-independent default), `times` for
the times to predict or simulate, one transition per value, `state_sets` for
the states to total, `n_draws` for draws or bootstrap refits, `geom` for the
kind of chart, and `id_var`, `time_var`, `y_var`, `p_var`, `p2_var` for column
names. New arguments should reuse these names.

### Model fitting

`mostm()` in `R/mostm.R` is the only exported fitting function. Its `engine`
argument chooses the engine that fits the cumulative-logit transition model:
`"mostr"` (the default, built-in compiled C++ engine using base R
`stats::model.frame()` / `stats::model.matrix()`, zero external modeling
dependencies), `"orm"` (pure `rms::orm()`, in `Suggests`), `"vglm"`
(`VGAM::vglm()`), or `"blrm"` (`rmsb::blrm()`, in `Suggests`). The name
`engine` leaves `backend` free, so a blrm fit can pass rmsb's own `backend`
(rstan or cmdstan) through `...`.

```mermaid
flowchart TD
    A["mostm(formula, data, ..., engine)"] --> B[Check engine arguments in ...]
    B --> C[Validate data, offsets, required id_var and time_var; engine-specific formula checks; evaluate weights and subset once]
    C --> D{engine}
    D -->|mostr| E0["mostm_fit_mostr: base R model.frame/matrix + C++ Schur-Newton"]
    D -->|orm| E["mostm_fit_orm: pure rms::orm"]
    D -->|vglm| F[mostm_fit_vglm: VGAM model build]
    D -->|blrm| G[mostm_fit_blrm: rmsb::blrm]
    E0 --> H[Fit and aligned fitting rows]
    E --> H
    F --> H
    G --> H
    H --> I[Stored refit data, starting profiles, refit argument values, settings]
    I --> J[mostm call and markov_engine attribute]
    J --> K{mostr, orm, or vglm, and not a bootstrap refit?}
    K -->|yes| L[robcov_mostr, robcov_orm, or robcov_vglm]
    K -->|no| M[Fit returned]
    L --> M
```

- Shared arguments are named and handled once in `mostm()`: `id_var`,
  `time_var`, `p_var`, `p2_var`, `first_followup_time`, `weights`, `subset`,
  and the patient-clustered covariance settings `type` and `cadjust`. `data`
  must be a data frame. `id_var` has no default: a missing or `NULL` value
  stops with `stop_missing_mostm_id_var()`, and `validate_markov_id_var()`
  requires one column name present in `data`. The `time_var` column must also
  be present, because every fit stores its starting profiles. `p_var`
  (default `"yprev"`) and `p2_var` (default `NULL`, a first-order model) name
  the previous-state columns; `validate_mostm_previous_state_vars()` requires
  single, distinct names, and a supplied `p2_var` and `p_var`, default
  included, must be columns of `data`; an unchecked default would be recorded
  on the fit and skip the `absorb` check. Duplicate ID-time rows warn
  (`warn_duplicate_markov_id_time()`).
- `absorb` and `gap_var` are recorded in the settings and checked before
  fitting, except in coefficient-only bootstrap refits, which reuse the
  checked values (a resample without a death would fail the first check).
  `validate_mostm_absorb()` (`R/markov-settings.R`) evaluates the response on
  the rows `subset` selects (`mostm_subset_row_index()`) and refuses labels
  that are not states of the response, and rows whose `p_var`, or for a
  second-order fit `p2_var`, is absorbing; states are compared by label. It
  warns (`warn_outcome_only_states()`, class
  `mostr_warning_outcome_only_states`) about a state that occurs as an
  outcome but never as `p_var` and is not in `absorb`. Absorbing states are
  never inferred from the data, and there is no per-call `absorb`, so
  first-passage probabilities (treating a non-absorbing state as absorbing at
  prediction) are not available. `validate_mostm_gap_var()` requires a numeric
  gap column and numeric time, and on every row after a patient's first a gap
  equal to the time since the patient's previous row, within
  `sqrt(.Machine$double.eps)` relative; the full `data` is used, so a
  `subset` that leaves out visits does not create false mismatches.
- For `"orm"` and `"blrm"`, `mostm_check_data_dependent_bases()` refuses
  `splines::ns()`, `splines::bs()` and `stats::poly()` (unless `raw = TRUE`)
  anywhere on the right-hand side. `orm_model_matrix()` and
  `rms::predictrms()` evaluate the stored formula again on the prediction
  rows, so these terms get knots or orthogonal polynomials from those rows: on
  2026-11-13 their design matrices for 40 profiles differed from the fitted
  ones by up to 0.5, and the average SOPs by up to 0.04
  (`benchmarks/local/settings-refactor/spline-covariates.R`). VGAM keeps the
  fitted `predvars`, and its SOPs agreed to 1e-16.
- For `"orm"` and `"blrm"`, `mostm_check_inline_factors()` stops before
  fitting when the right-hand side of the formula calls `factor()`,
  `as.factor()`, `ordered()`, or `as.ordered()` (found at any depth by
  `formula_inline_factor_calls()`; the response is not searched). rms names
  the design columns of such a term after the variable (`x=2`), while
  `stats::model.matrix()` names them after the call (`factor(x)2`), so rms 8.1
  fails with "subscript out of bounds". The error asks for a factor column of
  `data`, and, when the time variable is converted, for a factor time column
  with `first_followup_time`. `"vglm"` builds its own model frame and fits
  these terms.
- For `"blrm"`, a `ppo` formula goes through both checks above, whose
  `where` argument names it in the message ("the `ppo` formula"); the
  defaults keep the main-formula messages. Its design is built
  by the same `rms::predictrms()` call (`second = TRUE`) as the main formula,
  so it has the same problems (with `ppo = ~splines::ns(time, 2)`, the `ppo`
  design of two days' rows differed from the fitted one by up to 0.99). A
  `ppo` without `cppo` (`NULL` counts as absent) stops with
  `stop_blrm_ppo_without_cppo()`: `rmsb::blrm()` would then fit a separate
  effect at every cut-point, and the prediction code handles only constrained
  fits. Both checks read the evaluated values in `refit_args`, so a `ppo`
  given as the name of a formula works. Issue #46.
- For every engine, `mostm_check_random_effects()` stops before fitting when
  the right-hand side of the formula calls `cluster()` or `mix_re()`, with or
  without a package prefix (found by `formula_rhs_calls()`, the search that
  `formula_inline_factor_calls()` also uses). From rms 8.2 on, `rms::orm()` fits
  these terms as random effects, but the SOP functions would predict at a random
  effect of 0, which is not the average over patients, and `robcov_orm()` knows
  nothing about them. `VGAM::vglm()` and `rmsb::blrm()` do not recognize the
  other forms and would fit them as ordinary predictors, such as a straight-line
  effect of the patient ID number. The one form allowed is an unprefixed
  `cluster(id)` with `"blrm"`, the random intercept behind `include_re`; the
  variable inside it need not be the patient ID (see `include_re` below). The
  check reads only the formula, so it behaves the same for every rms version;
  `cluster()` itself comes from rms from version 8.2 on and from rmsb before.
- For every engine, `mostm_check_strata()` stops before fitting when the
  right-hand side calls `strat()`, with or without the `rms::` prefix (found
  by `formula_rhs_calls()`). Stratification is a Cox-model idea
  (`rms::cph()`); `rms::orm()` and `rmsb::blrm()` drop the term from the
  model without a warning, and `VGAM::vglm()` fits it as an ordinary
  predictor (#59). The `strat` special that `orm_model_matrix()` in
  `R/sops-backends.R` removes from the design therefore no longer occurs in
  new fits made by `mostm()`; that code stays for fits saved before the
  check existed.
- Engine arguments go through `...`. `mostm_check_engine_args()` compares
  their names with `mostm_engine_args()`: the formals of `rms::orm()` and
  `rms::orm.fit()`; of `mostm_fit_vglm()`, `VGAM::vglm.control()`, and VGAM's
  categorical-family control; or of `rmsb::blrm()`. A name that belongs to
  another engine is an error naming that engine. Unknown names are errors for
  `"orm"` and `"vglm"`; `"blrm"` passes them on, because `rmsb::blrm()` hands
  its own `...` to the Stan optimizer. `x`, `y`, `x.arg`, `y.arg`, and `offset`
  are rejected (the design matrix and response are always kept). `xij` and
  `form2` (directly or inside `control`) are refused for `"vglm"` by
  `mostm_check_vglm_xij()`: they give a predictor a different value in each
  linear predictor, which the SOP recursion, the delta method and `plot_lp()`
  cannot represent, since they build only the ordinary design matrix (#45).
  `form2` stays in `mostm_engine_args()` so that it reaches this refusal. `type`,
  `cadjust`, and `weights` are rejected for `"blrm"`. The other engines'
  argument lists are looked up only when a name is not accepted, because the
  blrm list loads rmsb and rstan, which would slow every orm or vglm fit and
  bootstrap refit.
- `mostm_fit_mostr()` (`R/mostr-fit.R`) implements the native zero-`rms`
  `"mostr"` engine for pure proportional-odds formulas without `s()` or
  `non_po`, returning an S3 `"mostr_fit"` object built on pure base R
  `stats::model.frame()`, `stats::model.matrix()`, `stats::terms()` (preserving
  `predvars`, `xlevels`, `contrasts`, `assign`, `na.action`), native response
  recoding (`mostr_recode_y()`), native `robcov_mostr()`, and exported S3
  methods (`coef`, `vcov`, `logLik`, `nobs`, `terms`, `formula`,
  `model.frame`, `model.matrix`, `predict`, `print`, `summary`, `set_coef`).
  Because it uses standard `predvars` and `xlevels`, `"mostr"` natively
  supports `splines::ns()`, `splines::bs()`, `stats::poly()`, and inline
  `factor()` terms without loading `rms` or `Hmisc`. `mostr_solve_core()`
  optionally compresses duplicate `(x_i, y_i)` rows into exact weighted
  sufficient statistics (`cpp_mostr_compress_rows()` in `src/mostr_pipeline.cpp`,
  gated by `mostr_use_fast_path()`) and calls `cpp_mostr_fit()`
  (`src/mostr_solver.cpp`). `src/mostr_boot_batch.cpp`
  (`cpp_mostr_bootstrap_batch()`, coordinated with `R/mostr-bootstrap-fast.R` and
  `R/sops-bootstrap-batch.R`) runs all `B` ordinary-bootstrap or FWB
  `"mostr_fit"` refits in a single C++ call with exact in-place
  `splines::ns(x, df)` (`basis_type = 1L`) and `rms::rcs()` (`basis_type = 0L`)
  knot/basis recomputation.
- When `engine = "mostr"` receives penalized smooth terms `s(...)` in `formula`
  or a one-sided `non_po = ~ ...` formula, `mostm()` dispatches to
  `mostm_fit_mostr_nonpo()` (`R/mostr-splines-nonpo.R`, `is_nonpo = TRUE`).
  `s()` is parsed purely from the formula AST without exporting an `s()`
  function, builds orthogonalized natural cubic spline bases (unpenalized
  linear + unit-variance curved modes with exact integrated squared
  second-derivative identity penalty `I`; smooth interactions penalize both
  linear and curved deviations toward `0`), constructs state-axis bases $B_t$
  ($I_G$, $\mathbf{1}_G$, cubic B-spline, or smoothest eigenfunctions) with
  normalized ridge + 1st-difference penalties, and calls `cpp_mostr_nonpo_fit()`
  (`src/mostr_nonpo.cpp`) for damped Newton + Laplace quasi-REML smoothing
  selection and Wood (2016) unconditional covariance. Internally, the fit
  retains the unconstrained log-spacing parameterization
  `theta_internal = [alpha_mid, beta, log_gap_1..G, gamma]` and its covariance
  `var_internal` / `orig.var_internal` so compiled SOPs, bootstrap refits, and
  MVN draws (`generate_sop_coefficient_draws()`) never cross thresholds (custom
  public-scale `vcov` matrices passed to MVN are mapped via the exact inverse
  Jacobian `J^{-1} V J^{-T}`). On the public surface (`coef()`, `vcov()`,
  `get_vcov_robust()`, `print()`, `summary()`, and `bootstrap_coefs()`),
  `mostr_nonpo_theta_to_public()` and `mostr_nonpo_vcov_to_public()` (`J V J^T`)
  expose the derived baseline cumulative-logit intercepts (`"Intercept"` for
  $K = 2$ or `"y>=<state>"` for $K \ge 3$) followed by location slopes and
  `non_po` shifts, matching pure-PO `mostr_fit` verbatim (`set_coef()` accepts
  both public strictly decreasing thresholds and internal vectors). Downstream
  SOPs, MVN, and batched bootstrap/FWB dispatch through
  `compile_sop_nonpo_plan()`, `cpp_run_sop_nonpo_batch()` (`src/sops_fast.cpp`),
  and `cpp_mostr_nonpo_bootstrap_batch()` (`src/mostr_nonpo.cpp`), with exact
  `options(mostr.fast_path = FALSE)` pure-R parity. The anchor threshold
  `kmid` (from the median state of the fitted data) is part of `nonpo_spec`:
  an R-path bootstrap/FWB refit that reuses the full fit's spec
  (`spec_override`) solves and reads its parameters with the full fit's
  `kmid`, not the resample's median, as the compiled batch does. With
  `options(mostr.bootstrap_refit_sp = TRUE)` the batch re-estimates `sp` per
  draw by quasi-REML; for ordinary bootstrap draws it receives the draw counts
  (`pat_copies`) and `eval_J_cluster()` scores a patient drawn k times as k
  clusters (k (s/k)(s/k)^T, penalty share split over all copies), as an R
  refit of the materialised resample with fresh ids does, while FWB weights
  stay one weighted cluster per patient. A smoothing parameter fixed at 0
  (`s(..., sp = 0)`, `non_po_sp = 0`) leaves its block unpenalised:
  `eval_penalty_logdet_and_traces()` drops it from the penalty
  log-determinant and its directions from the rank (restricting a shared
  component to the range of its positive-`sp` blocks), so REML selection of
  the other `sp` works. Variables
  inside `s()` other than its predictor (`k`, `sp`) are settings, so
  `mostr_data_vars()` leaves them out of the missing-value model frame and
  of the check that `non_po` variables appear in `formula`; the `bmostr`
  model frames (`R/bmostr-fit.R`, `R/bmostr-priors.R`) use it too. Analytical
  `method = "delta"` is refused for `engine = "mostr"`
  (`stop_delta_mostr_unsupported()`, class `mostr_delta_unsupported_engine`)
  while staying intact for `engine = "orm"` and `engine = "vglm"`.
- `engine = "bmostr"` (`R/bmostr-priors.R`, `R/bmostr-fit.R`, S3 class
  `"bmostr_fit"`) fits a Bayesian version of the same `s()` + `non_po`
  non-crossing log-spacing model via `stanli` (`Suggests`, zero C++ compile,
  no `rms`/`mgcv` dependency). `bmostr_parse_re()` strips lme4-style
  uncorrelated random effects (`(1 | g)`, nested `(1 | g1 / g2)`,
  `(1 + x || g)`, `(0 + x | g)`), refuses correlated slopes `(1 + x | g)` in
  v1, warns on small-$J$ ($J \le 3$) random slopes, and hands the remaining
  fixed-effects formula to `mostr_build_nonpo_design()`. `default_priors()`
  and `bmostr_resolve_priors()` manage the centered baseline Dirichlet simplex
  prior (`conc = 1 / (0.8 + 0.35 * max(K - 3, 0))`, yielding `alpha_mid` and
  `delta` deterministically with zero manual Jacobian), `b_yprev`
  (`student_t(3, 0, 10)`), `b` (`normal(0, 5)`), `sds`, `sd_non_po` (single-$\tau$
  Kronecker Cholesky prior `W = tau * (L_time * Z * L_state')` precomputed in
  R), and `sd` priors, with `sample_prior = c("no", "only")` and lossless
  sufficient-statistics row compression (`compress = TRUE`). Downstream
  `sops()`, `avg_sops()`, `state_time()`, `avg_state_time()`, `comparisons()`,
  `avg_comparisons()`, `inferences()`, `get_draws()`, and plotting functions
  route `bmostr_fit` through `bmostr_predict_sops_draws()` into
  `cpp_run_sop_nonpo_batch()` (with pure-R fallback `bmostr_predict_sops_r()`
  under `options(mostr.fast_path = FALSE)`), using fitted posterior RE draws
  for observed levels (`re_mode = "fitted"` default) and 9-point Golub-Welsch
  Gauss-Hermite quadrature over $\mathcal{N}(0, \sum \sigma_r^2 x_r^2)$ for
  unseen levels or `re_mode = "marginal"` / `include_re = FALSE` (keeping
  conditioned `by` subgroup REs at their fitted draws). Random slopes whose
  variable SOP prediction changes along the trajectory (time, gap, previous
  state(s); `bmostr_re_dynamic_vars()`) are evaluated on each visit's and
  origin state's design rows (`bmostr_sop_visit_frames()`, the same rows
  `compile_sop_nonpo_plan()` builds), as in the Stan likelihood: fitted draws
  enter as per-row plan columns, and each marginalized such slope gets its own
  tensor Gauss-Hermite dimension (`bmostr_re_quad_grid()`, at most 3
  dimensions) instead of joining the combined static SD. Record-updated
  starting-state weights take one RE offset per patient, so fitted dynamic
  slopes on missing-start stored patients are refused there. `bmostr_compute_diagnostics()`
  also stores post-warmup per-chain NUTS sampler parameter matrices
  (`diagnostics$sampler_params`) and log-posterior (`diagnostics$lp`), and
  `R/bmostr-bayesplot.R` provides `bmostr_public_draws_theta()` (transforming
  internal unconstrained `draws_theta` draw-by-draw into public baseline
  cumulative-logit intercepts `"Intercept"` / `"y>=<state>"`, location slopes,
  and `non_po` shifts for exact `coef()`, `vcov()`, `print()`, and `summary()`,
  while keeping `draws_theta` untouched for compiled C++ SOPs and
  `posterior_predict()`), plus `as.array()`, `as.matrix()`, delayed
  `posterior::as_draws*()` methods, and delayed `bayesplot::nuts_params()` /
  `bayesplot::log_posterior()` methods (keeping both `posterior` and
  `bayesplot` in `Suggests`) for `bmostr_fit` (including derived baseline
  thresholds `Intercept[y>=<label>]`) and all six draw-bearing `markov_*`
  output classes. For `bmostr_fit`, `select_posterior_draws()` preserves
  balanced chains across subsampled draws via `bmostr_chain_map` and
  propagates `.chain` and `.iteration` through `sops()`, `avg_sops()`,
  `state_time()`, `avg_state_time()`, `comparisons()`, `avg_comparisons()`,
  and `get_draws()`. `R/bmostr-ppc.R` adds the exported `posterior_predict()`
  S3 generic (`posterior_predict.bmostr_fit()` and `posterior_predict.default()`)
  returning plain `S x N_col` integer matrices (`1..K`) ready for
  `bayesplot::ppc_*()`, supporting both full forward Markov simulation
  (`type = "trajectory"`, default — with absorbing-state carry-forward,
  unobserved non-absorbing visit masking when `newdata = NULL`, longitudinal
  1-to-1 alignment (refusing repeated `(id, time)` pairs, which would share
  one trajectory), baseline counterfactual expansion, 1st- and 2nd-order
  Markov chains, and group-persistent random effects under
  `re_mode = "marginal"` vs `"fitted"`) and conditional one-step draws
  (`type = "one_step"`).
- `mostm_fit_orm()` delegates directly to pure `rms::orm()` (`Suggests`) with
  no hybrid interception. `mostm_fit_blrm()` calls `rmsb::blrm()` with
  `x = TRUE, y = TRUE` and rebuilds the fitting rows with
  `markov_rms_model_frame()`. `mostm_fit_vglm()` in
  `R/vglm_helpers.R` builds the model as `VGAM::vglm()` does, with rms formula
  helpers. The returned fit has one VGAM assignment per inline rms basis
  column (`split_rms_basis_assign()`). The fit itself uses that per-column
  assignment only when `constraints` names single basis columns; otherwise it
  uses VGAM's one assignment per term, because `VGAM::cm.VGAM()` matches
  `parallel` formulas and `constraints` names against the assignment names,
  and a term such as `rms::rcs(time, 4)` would match nothing (#42). For the
  same reason it refuses a `parallel` formula that names a basis term whose
  columns `constraints` names. Prediction
  uses the per-column constraint matrices, which do not depend on the
  assignment. Its `family` defaults to
  `VGAM::cumulative(reverse = TRUE, parallel = TRUE)`, the same
  proportional-odds model as `"orm"`. It takes `etastart` and `mustart` from
  the model frame, so starting values lose the rows that `subset` or
  `na.action` remove.
- After the engine fit, `mostm()` stores the refit data and starting profiles
  (`markov_prepare_stored_data()`, `markov_attach_model_data()`), replaces the
  engine's call with the matched `mostm()` call including the resolved
  `engine` (`markov_set_model_call()`), and records the `markov_engine`
  attribute (`markov_set_engine()`). `"orm"` fits always receive the
  package-owned patient-clustered sandwich (`robcov_orm()`), and `"vglm"` fits
  are always returned as a `robcov_vglm` object holding the `vglm` fit in
  `$vglm_fit`; only bootstrap refits skip this step (see below).
  `get_vcov_robust()` returns the stored covariance of either engine unless
  `cluster`, `bread`, `type` or `cadjust` is given. Then it recomputes from
  the engine fit, and without `cluster` it treats the rows as independent.
  Before
  `robcov_orm()`, a non-logistic orm family stops with
  `stop_unsupported_markov_link()`, the classed error `validate_markov_model()`
  raises, so such fits fail at fit time rather than in the sandwich code.
- `compute_scores_orm()` gives the per-row scores used by `robcov_orm()` and by
  the unconditional variance. It writes each row's derivative with respect to
  its linear predictors without `1 - plogis(eta)` or a difference of
  cumulative probabilities in a denominator: `-plogis(eta_1)` for the lowest
  state, `plogis(-eta_M)` for the highest, and for a middle state the
  probability `plogis(a) plogis(-b) (-expm1(b - a))`. The older form rounded
  to 0 when the observed state's fitted probability fell below about 1e-16, a
  gross outlier for example (#48).
- Every matrix that robust covariance or unconditional variance inverts is
  accepted or refused by one rule, `markov_correlation_positive_definite()` in
  `R/robcov_orm.R`, which checks the correlation matrix so that covariate
  units do not matter: `orm_model_bread()`, the vglm checks in
  `R/robcov_vglm.R`, and the bread of unconditional variance
  (`delta_validate_named_matrix(positive_definite = TRUE)` in
  `R/sops-delta-unconditional.R`). Covariances that are only multiplied by
  Jacobians (`positive_semidefinite = TRUE`) keep a raw eigenvalue rule,
  because a zero variance is allowed there and cannot be scaled to a
  correlation. The vglm observed information
  (`compute_observed_bread_vglm()`) differentiates the scores with a step of
  `eps^(1/3) * max(|beta_j|, 1 / max|X_vlm[, j]|)` for each coefficient,
  which follows the coefficient's units, and measures the asymmetry of the
  score Jacobian against `sqrt(|J_ii J_jj|)`.
- For a penalized orm fit, `robcov_orm()` subtracts each sandwich unit's
  equal share of the penalty gradient `P beta` (`fit$penalty.matrix` applied
  to the non-intercept coefficients) from that unit's score sum before
  forming the meat: `1/G` per patient with a cluster, `1/n` per
  positive-weight row without one. `compute_scores_orm()` returns
  log-likelihood scores, which sum to `P beta` rather than zero at a penalized
  estimate; left in, they add `(P beta)(P beta)' / G` to the meat (#49). The
  bread is already the inverse of the penalized information
  (`orm_model_bread()`). Unpenalized fits skip the step and are unchanged.
- Downstream code reads the patient column with `markov_require_id_var()` in
  `R/markov-model-data.R`, which returns an explicit `id_var` argument or the
  one stored by `mostm()` and otherwise stops; no column name is guessed. The
  same holds for `resolve_delta_cluster()` in `R/sops-delta-unconditional.R`,
  which serves analytical inference with conditional and unconditional
  variance: without an explicit `cluster`, it needs the stored fitting data
  and `id_var`, and never treats rows as separate patients. Such errors are
  reachable only for objects whose `mostm()` metadata were removed. An
  explicit `cluster` must split the fitting rows into the same groups as the
  stored patient column (one patient per cluster, labels free). Otherwise it
  is refused, because a reordered vector, row-level IDs or site IDs would give
  covariances that are not clustered by patient (#53).
- A cluster vector longer than the fitted rows is aligned by
  `align_cluster_orm()` and `align_cluster_vglm()` from the rows that the
  fit's `na.action` omitted. A `Hmisc::na.delete` record (class `"delete"`)
  lists those rows in `$omit` next to per-variable counts in `$nmiss`, so
  only `$omit` is read.
- `validate_markov_model()` in `R/sops-backends.R` accepts a model only when
  `markov_model_engine()` matches its class. Raw engine fits and fits from the
  removed `orm_markov()`, `vglm_markov()`, and `blrm_markov()` lack the
  attribute and are rejected with a pointer to `mostm(engine = ...)`. The
  public function that was called checks the model once; the engines, the
  execution plan and the analytical inference code below it take a checked
  model. Likewise the number of thresholds is checked once per call, when
  `markov_msm_build()` builds the designs, and not again for each set of
  coefficients.
- Fits that reach mostr without passing `mostm()`'s formula checks are caught
  later. `validate_markov_model()` and `validate_robcov_orm_fit()` in
  `R/robcov_orm.R` reject orm fits that hold random effects
  (`orm_has_random_effects()` looks for `sigma`, `sigma1`, `sigma2`, or `gamma`),
  such as a fit saved before the formula check existed or a raw fit passed to
  `get_vcov_robust()`. `validate_robcov_orm_fit()` also reports a failed fit
  through `stop_failed_orm_fit()`, the message `mostm_fit_orm()` uses, because a
  failed fit from rms 8.2 or later holds only `fail = TRUE`.

`inferences()` adds Wald null tests (`statistic`, `p.value`, `s.value`, and a
`null` attribute) through `add_null_test()` in `R/sops-result-helpers.R`, after
every non-Bayesian inference method. `resolve_inference_null()` in
`R/sops-inference.R` turns the default `null = "auto"` into 0 for difference
comparisons, 1 for ratio comparisons (read from the stored
`comparison_args`), and no test for SOP and average-time objects. The same
function rejects a zero null for ratios before any method runs. Internal
replays that call `inferences()` on intermediate SOP objects therefore never
add tests, and the warnings for Bayesian outputs or missing standard errors
fire only when the user supplied a numeric null.

The test follows the result's `conf_type` attribute, so that it agrees with
the interval reported next to it (#57; `dev/decisions.md`, 2026-11-17).
`"wald"` gives the Wald test `(estimate - null) / std.error`. `"logit"`, the
default interval of delta SOPs, gives a Wald test on the logit scale with
standard error `std.error / (estimate (1 - estimate))`, the quantity
`delta_interval_bounds()` builds the interval from. It needs a null strictly
between 0 and 1. `"perc"`, the default of the draw-based methods, gives no
test, as in marginaleffects, and a warning if the null was explicit. Every
caller, including `interpolate_sops()` replaying a stored null, goes through
this one rule. Interpolated delta SOPs keep `conf_type = "logit"`, but their
limits are linear interpolations of the logit limits, not a logit interval
rebuilt from the interpolated estimate and standard error. Near p = 0.05 at
interpolated times, test and interval can therefore still differ slightly. The s-value is computed from `pnorm(log.p = TRUE)`, so it stays
finite when the p-value underflows to 0.

Ratio comparisons follow R arithmetic in `comparison_value()`
(`R/sops-comparisons-reduce.R`): `x / 0` is `Inf` and `0 / 0` is `NaN`.
`compute_ci_from_draws()` (`R/sops-draws.R`) keeps infinite draws in the
percentile limits. It sets the standard error of a group with an infinite
draw to `NA`, and leaves out `NaN` draws with a warning that gives their
number. The ordinary bootstrap produces `0 / 0` when a resample has no
patient in a state, because both arms then give that state probability 0.

A comparison whose `variables` column is not used by the model is 0 (1 for a
ratio) by construction. As in marginaleffects 1.0.0, such calls run without a
message, and `drop_unused_comparison_uncertainty()` in
`R/sops-result-helpers.R` sets `std.error`, `statistic`, `p.value`, `s.value`,
`conf.low`, and `conf.high` to `NA`. `inferences_impl()` applies it after
every method, including the null test, and `set_avg_comparison_attrs()` in
`R/sops-comparisons-setup.R` applies it to the posterior summaries of blrm
comparisons. It acts only on `markov_comparisons` and `markov_avg_comparisons`
objects, so SOPs and times predicted under the same `variables` keep their
standard errors. `comparison_variable_unused()` decides from the model's
columns, `markov_model_variables()` in `R/markov-model-data.R`: the variables
of the right-hand side of the stored formula (`sformula` for orm and blrm, plus
blrm's partial proportional-odds `zsformula` and its `cluster()` column from
`clusterInfo`; `formula()` of the inner vglm fit for `robcov_vglm`), together
with the result's `p_var` and `p2_var`. Because `all.vars()` reads names inside
calls, `rms::rcs(age, 3)`, `poly()`, and interactions count. Coefficients are
never inspected. When no formula can be read, or it contains `.`, the result
is left alone. A column absent from the data is still an error ("Variables not
in data: ...").

The fitted cohort is the patients with at least one fitted row.
`markov_prepare_stored_data()` removes the rows of all other patients from the
stored refit data and returns their IDs (`dropped_ids`), which `mostm()` turns
into a `mostr_warning_dropped_patients` warning. Bootstrap resamples and the
cohort each draw standardises over therefore hold the same patients as the
estimate. Patients excluded by `subset` are not counted as dropped.

An `inferences()` run owns the inference columns (`inference_columns()`) and
the attributes listed in `inference_attributes()`
(`R/sops-result-helpers.R`). `inferences_impl()` clears both with
`clear_inference_results()` before it starts, for all results except `blrm`
posterior results, so a result passed in again keeps nothing of the earlier
run and `attr(x, "method")` names the run behind every inference attribute.
`time_in_state()` chooses its uncertainty from that method alone.

Ordinary and fractional weighted bootstrap refits (`update_bootstrap_model()` in
`R/bootstrap_helpers.R`) are restricted to `mostm()` fits. They always resample
the refit data stored on the fit (`markov_model_refit_data()`); the public API
(`sops()`, `avg_sops()`, `state_time()`, `avg_state_time()`, `comparisons()`,
`avg_comparisons()`, and the plots) has
no argument for separate refit data. SOP results carry the stored data in their
internal `refit_data` attribute, and `stored_refit_bootstrap_data()` in
`R/sops-bootstrap-inference.R` reads it back or errors when a model has none.
User-supplied `newdata` only changes the prediction profiles, never the refit
data. `bootstrap_model_coefs()` resamples the same stored data, clustered on the
fit's stored `id_var`. The low-level
helpers (`fast_group_bootstrap()`, `materialize_bootstrap_sample_indexed()`,
`apply_to_bootstrap()`, `bootstrap_analysis_wrapper()`, and
`drop_absent_states()`) are internal. `fast_group_bootstrap()` gives
each copy of a patient drawn more than once its own character `new_id`
(`"<id>_1"`, `"<id>_2"`), numbered by sampled position so that factor,
character, and integer IDs give the same resamples; refits and the averaged
cohort use `new_id` as the patient ID.

A resample can lack a state as an outcome, as a previous state, or both.
`drop_absent_states()` (in `R/markov-data.R`) treats the two roles
separately (#54). The refit's outcome states are the states that the
response column (`response_col`) of the resample holds; each factor state
column, the response and each previous-state column, loses only the levels
it does not hold itself (`droplevels()`, which keeps the level order and
ordered factors), and numeric and character state columns stay unchanged.
It returns the labels of the outcome states and absorbing states present
(`ylevels`, `absorb`), the missing outcome labels, and `levels_dropped`, which
says whether a column lost a level that the original data hold (the original
coefficients then cannot start the refit). A state that only a
previous-state column holds, for example a state some patients start in
but nobody in the resample moves into, is a starting state of the refit and
not an outcome state, as in `mostm()` on the full data: first-order
prediction starts those patients from it and the zero-padding below gives it
probability 0. Pooling the columns instead kept such a state among the
refit's states while the refit had one outcome state fewer, so the draw
failed, and the bootstrap lost exactly the draws in which the probability of
entering the state is 0. The
states are never renumbered: the refit's response categories, previous-state
levels, intercepts, and coefficient names keep the original labels, so
supplied prediction profiles and `variables` values need no translation, and
a numeric `yprev` keeps its numbers, which matters for linear or spline terms
such as `rcs(yprev, 3)`. Empty levels must go, because `rms::orm()` cannot fit
an empty response category or an empty previous-state level (VGAM drops the
latter itself); when no state is missing the data are left exactly as they
are. States are matched by label (`as_state_labels()`), never converted to
numbers, so text labels on factor columns work as numbers do. The state order
is `y_levels`, then any other labels of the original response
(`observed_state_labels()`, which follows `state_column_labels()`: factor
level order, or sorted values). The state columns come from
`bootstrap_state_columns()` in `R/bootstrap_helpers.R`: the response column
read from the model formula (`bootstrap_response_column()`, so
`ordered(state) ~ ...` handles `state`), plus `p_var` and `p2_var` in the SOP,
comparison, and time-benefit bootstrap paths and in
`bootstrap_model_coefs()`. Factor covariates are never treated as states.
In `bootstrap_model_coefs()`, a resample whose previous-state column lacks
its reference (first observed) level refits the contrasts against another
level, so that row's intercepts and the coefficients of every term involving
the column are set to `NA` (positions from the fit's term information,
`bootstrap_coef_positions()`: rms `$assign` after the `non.slopes`
intercepts, vglm `@assign` through the constraint-matrix widths), and one
warning counts the rows. The SOP paths pass the present labels to
`predict_markov_sops()` in the refit's settings
(`markov_settings_update(settings, y_levels = state_factor(ylevels))`), a
factor that keeps the state order (`factor()` would sort text labels), and pad the missing states with
probability 0 by label: positionally into the full state matrix in
`inferences_bootstrap()`, by merging on `state` in
`complete_bootstrap_sop_states()` for `by` groups, and by name in
`complete_comparison_sops_array_states()` for time benefit. The draws of `by`
groups and of individual SOPs therefore carry `state` as a factor;
`summarize_refit_draws()` gives them the type of the result's `state` (a
number for a numeric response, through `coerce_state_like()`) before they are
stored, because `interpolate_sops()` joins draws to the result with
`data.table`, which refuses to join a factor to a number. The native and
reference recursions index states through `y_levels`, so a state set with a
gap such as `1, 3, 4` needs nothing else. Earlier versions renumbered the
present states to `1, 2, ...`; supplied profiles then kept the original
labels, so a profile in a missing state was predicted from the next state
and a profile in the last non-absorbing state was read as absorbing.

A refit without a state cannot predict for a profile that starts in it. With
supplied `newdata`, the same profiles are predicted in every draw, so
`check_bootstrap_starting_states()` in `R/sops-bootstrap-inference.R`
compares each resample's sampled IDs (`fast_group_bootstrap()`) with the
patients holding each starting state in a previous-state column of the refit
data (a profile needs the state as a previous state, to estimate leaving
it), before any refit, and stops with the states, their resample counts, and
a pointer to FWB, in the style of `check_bootstrap_by_groups()`. The
presence of each state in each resample comes from
`bootstrap_state_presence()` in `R/bootstrap_helpers.R`. Two more checks run
in the same places. `check_bootstrap_second_order_outcomes()` refuses a
second-order fit when a resample holds a state in a previous-state column
but never as the response, because the second-order recursion looks up
every starting state among the outcome states and cannot predict from one
that is not (#55). `check_bootstrap_constraint_outcomes()`
(`R/bootstrap_helpers.R`) refuses a `vglm` fit with explicit `constraints`
(`bootstrap_has_explicit_constraints()`) when a resample lacks an outcome
state: the constraint matrices have one row per cut-point of the full fit.
`bootstrap_model_coefs()` runs this check too, with advice that does not
mention FWB. The starting
states come from `bootstrap_starting_states()`: the `p_var` and `p2_var`
values of the stored prediction rows when `newdata` was supplied, plus any
values that `variables` sets for those columns (which `sets_starting_state()`
already refuses for the bootstrap). Stored-profile averages predict each
resample's own patients, whose starting states are present by construction.
The check runs in `inferences_bootstrap()` and in the time-benefit
bootstrap; FWB keeps every patient and needs none. A target state missing
from a resample keeps probability 0.

A draw fails when its analysis function returns `NULL` after a warning
(`"Bootstrap model fitting failed: ..."`, `"soprob_markov failed: ..."`).
`apply_to_bootstrap()` and `apply_to_fwb_bootstrap()` run each draw through
`run_draw_recording_failure()`, which keeps the draw's last warning message in
a `mostr_failed_draw` marker (also in parallel workers), and
`collect_failed_draws()` turns the markers back into `NULL` with the messages
in a `"failure_reasons"` attribute. The callers then use
`keep_successful_draws()` instead of filtering `NULL`s: it warns once with the
number of failed draws and the first reason, and stops with "All bootstrap
iterations failed." and that reason when every draw failed.
Parallel workers attach the packages from `bootstrap_worker_packages()`: the
engine's packages plus, through `bootstrap_formula_packages()`, the package of
every function the model formula calls by bare name (rms for `rcs()`), looked
up in the formula's environment; without them every refit failed.

The ordinary bootstrap refits each resample on all of its patients, so a state
missing from one `by` group but present elsewhere still has its coefficients.
A whole group can, however, be absent from a resample, leaving that draw
without an estimate for the group. For stored-profile averages with `by`,
`check_bootstrap_by_groups()` maps each resample's sampled IDs
(`fast_group_bootstrap()`) to the starting profiles' group values before any
refit, and stops with the missing groups, their resample counts, and a pointer
to FWB. It runs in `inferences_bootstrap()` (which also serves `avg_state_time()` and
the SOP and time-in-state estimands of `avg_comparisons()`) and in the
time-benefit bootstrap. Supplied `newdata` profiles are fixed, so every group
is always present.

Without `newdata`, each bootstrap or FWB draw predicts for its own patients,
starting each from their row at the model's stored `first_followup_time`.
`markov_bootstrap_starting_rows()` (`R/markov-model-data.R`) picks these rows
by matching `as.character(time)`, the same match `markov_prepare_stored_data()`
uses to store the point estimate's starting profiles. It serves the draws of
`inferences_bootstrap()` and the time-benefit bootstrap, and the
`check_bootstrap_by_groups()` input. Picking the earliest row by sorting time
(`resolve_markov_prediction_data()`) would start from the wrong visit when
time is character (alphabetical order) or a factor whose levels are out of
visit order or include a visit before `first_followup_time`, whose rows stay
in the stored refit data although the fit drops them (#47). Patients come out
in the level order of `factor(id)`, as with that sort, so numeric-time draws
are identical. A patient with no row, or several, at that visit is an
internal error, because the point estimate has already required exactly one.

Refits evaluate the fitted model's stored `mostm()` call
(`bootstrap_model_call()`), so every refit calls `mostm()` again with the
original engine, the resampled data, bootstrap weights, and optional starting
coefficients. Refits keep `id_var`, which `mostm()` requires, but need only
the coefficients: `update_bootstrap_model()` evaluates the refit inside
`markov_with_coefficients_only_refit()`, which sets the package-level
`markov_refit_state` so that `markov_refit_coefficients_only()` is `TRUE` while
the refit runs. `mostm()` then skips the duplicate ID-time warning, the starting
profiles, and the patient-clustered covariance, so a `"vglm"` refit is a plain
`vglm` fit. The flag is restored on exit, also in parallel workers, where the
refit runs in the worker's own session. `suppress_orm_weights_warning()`
(`R/bootstrap_helpers.R`) hides rms's orm warning that its own validation and
bootstrap ignore weights, and only that warning: mostr never calls rms's
`validate()` or `bootcov()`, and its own bootstrap keeps the weights.
`mostm_fit_orm()` applies it to the fit and `suppress_expected_refit_warnings()`
to bootstrap refits of orm models. `mostm()` stores the values of the arguments the
user passed at fit time
(`markov_capture_refit_args()`, read back with `markov_model_refit_args()`),
and refits inline those values instead of re-evaluating the call's argument
expressions, which may refer to variables local to the user's fitting function
or changed after fitting; the refitted model's recorded call therefore holds
those values. A fit-time `coefstart` is inlined the same way unless the refit
supplies its own starting coefficients or drops starting values
(`drop_coefstart = TRUE`). `bootstrap_analysis_wrapper()` decides on starting
values in one place: when the sample contains every state, it refits with the
original coefficients (`use_coefstart = TRUE`) or the stored
`coefstart`, and retries once without any starting values if that refit errors
(for example, VGAM's non-conformable arguments after a covariate level drops
out). When states are missing, the refit has fewer intercepts, so it
is fitted without any `coefstart`, including the stored one. Only `vglm`
refits take starting coefficients, so `check_use_coefstart()` (called once by
`inferences()` and `bootstrap_model_coefs()`, before any work) refuses
`use_coefstart = TRUE` for any other model and for `inferences()` methods that
do not refit (`"mvn"`, `"delta"`); internal callers such as
`inferences_internal()` pass the already checked value on.
`bootstrap_analysis_wrapper()` also unsets the rms `datadist` option for the
duration of each refit (`options(datadist = NULL)`, restored on exit). rms
fitting functions read that option and stop when it names an object that does
not exist, but the coefficients do not depend on it, so refits neither read a
user's `datadist` nor write to the global environment. Row-aligned
arguments are not stored as values:

- Row `weights` are evaluated once at fit time (in `data`, enclosed by the
  frame that called `mostm()`; `markov_eval_prior_weights()`) and stored as the
  reserved
  column `.mostr_prior_weight` of the fitted and refit data
  (`markov_prior_weight_column()`, recorded in the
  `markov_prior_weight_column` attribute). Resampled rows keep their own
  weights: ordinary refits use `weights = .mostr_prior_weight`, and FWB refits
  use `.mostr_fit_weight`, the stored weight times the random weight.
  `mostm()` fits never fall back to unweighted refits; bootstrap data without
  the column
  are rejected. The column is removed from stored starting profiles.
- `subset` is evaluated once at fit time (`mostm()` passes the evaluated rows
  to the engine) and the stored refit data contain only the
  selected rows, so refit calls drop `subset`. They also drop `etastart` and
  `mustart`, which are aligned with the original rows. `offset` is rejected.

`update_bootstrap_model()` still refits a model without stored argument values
with `stats::update()`, but the bootstrap workflows reach it only through
internal helpers because they require the refit data stored by `mostm()`.

The `vglm` reverse-coding check in `validate_markov_model()` reads `reverse`
from the fitted family object (`family@infos()`, `vglm_family_reverse()`), not
from the model call, so it holds however the family was supplied.

Conditional variance accounts for coefficient estimation with prediction
profiles held given. Unconditional variance also accounts for sampled patients
and their contribution to coefficient estimation. It is available for supported
averaged results using stored patient profiles; supplied `newdata` requires
conditional variance. Individual results support conditional variance only.

Fits with case weights other than 1 (`mostm(weights = )`) support
conditional variance only, for every engine, because the unconditional
formula has not been checked with weights. `delta_resolve_vcov()`
(`R/sops-delta-inference.R`) calls `delta_reject_weighted_unconditional()`
(`R/sops-delta-unconditional.R`) as soon as unconditional variance is chosen,
explicitly or as the default for averages, so the error comes before any
derivative is computed and tells the user to pass `vcov = "conditional"`.
`delta_fit_case_weights()` reads the `prior.weights` slot of a vglm fit (the
inner fit of a `robcov_vglm`) or `weights` of an orm fit.
`get_delta_score_components()` repeats the check for direct internal callers.
Penalized orm fits are refused separately
(`delta_reject_penalized_orm_unconditional()`).

Case weights are used only to fit the model. `avg_sops()`, `avg_state_time()`,
and `avg_comparisons()` average over profiles with equal weight per profile,
so results differ from duplicating patients according to their weights; their
help pages and `mostm()`'s `weights` say so.

`inferences()` offers `method = "mvn"`, `"delta"`, `"bootstrap"`, and `"fwb"`
(`inferences_public_methods()`) and refuses `"score_bootstrap"`, which was
removed from the package, with an error that names the remaining methods.
`inferences()` hands every call to the unexported `inferences_internal()`,
which runs `inferences_impl()` inside the seed and fallback-notification
scopes. Internal replays that pass the outer method on,
`inferences_avg_time()` and `inferences_avg_comparisons_linear()`, call
`inferences_internal()` directly.

`include_re = TRUE` is meaningful only for `rmsb::blrm()` fits, the only fits
with random effects. `stop_include_re_without_blrm()` (`R/sops-backends.R`) is
called first in every public function with the argument (`sops()`,
`avg_sops()`, `state_time()`, `avg_state_time()`, `comparisons()`,
`avg_comparisons()`, and `soprob_markov()`) and stops for any other fit,
instead of letting the frequentist paths ignore it.

Which random intercept a prediction row gets is decided by name, in two steps
(`R/sops-backends.R`):

- `get_blrm_gamma_draws()` reads the posterior draws of the random intercepts
  and names every column by its cluster value (`name_blrm_gamma_draws()`).
  rmsb numbers clusters as `as.integer(as.factor(cluster))` and Stan names the
  draws `gamma[1]`, ..., `gamma[Nc]`, so `gamma[k]` is renamed to
  `levels(as.factor(model$clusterInfo$cluster))[k]`, using the number in the
  brackets. Columns without names are taken to be in the order of those
  levels, and columns with other names are taken to be named by cluster value
  already. Draws whose numbers are not exactly 1 to the largest cluster number
  of the fit are an error. `cache_blrm_gamma_draws()` reads the draws once per
  call through the same function, so the matrix that the chunked prediction
  loops pass down as `.gamma_draws` carries these names.
- `blrm_random_effect_matrix()` matches each prediction row to a column by
  name: the row's value of the variable inside `cluster()`, which rmsb records
  as `clusterInfo$name` (`blrm_cluster_var()`; `id_var` only when the fit does
  not record it). For `cluster(id)` that is the patient ID; for a fit with,
  say, `cluster(site)` it is the site, so the prediction rows must contain
  that column. A value that was not among the fitted clusters is an error. A
  row is never matched against Stan's cluster number: doing so gave patients
  whose IDs look like whole numbers the intercepts of other patients (#39).

The prediction rows keep every column of `newdata` or of the stored starting
profiles on the way to `predict_blrm_response_markov()`, including through the
stacked copies that `variables` makes, so a cluster column other than the
patient ID arrives there without further handling.

### Unobserved states and unknown starting states

Exact marginalization over unobserved visits (`y = NA`, `Ocens(lo, hi)` state
ranges, sparse/irregular schedules including `n_obs == 0`) and unknown baseline
starting states (`start_states`, `start_formula`) is supported exclusively for
`engine = "mostr"` and `engine = "bmostr"` (their default
`missing_states = "average"`). The external engines (`"orm"`, `"vglm"`,
`"blrm"`) refuse `"average"`, `Ocens()`, `start_states`, and `start_formula`,
and require explicit `missing_states = "drop"` for plain `NA` states. Second-order
models (`p2_var`) cannot be combined with unobserved states. Complete-data fast
paths (`!use_paths` and empty `miss_u_idx`) are bypassed with zero overhead.

```mermaid
flowchart TD
    A["mostm(..., missing_states, start_states, start_formula)"] --> B["markov_state_ranges + markov_path_layout (R/missing-states-plan.R)"]
    B --> C{engine}
    C -->|mostr PO| D1["mostm_fit_mostr_paths -> cpp_mostr_path_fit (src/paths.cpp, src/mostr_path_likelihood.h)"]
    C -->|mostr s()/non_po| D2["mostm_fit_mostr_nonpo_paths -> cpp_mostr_nonpo_path_fit (src/mostr_nonpo.cpp)"]
    C -->|bmostr| D3["mostm_fit_bmostr_paths -> A3 pure-Stan hybrid HMM + joint start_formula (R/bmostr-fit.R)"]
    D1 --> E["robcov_mostr_paths + markov_fit_start_weights (auto-REML, zero rms)"]
    D2 --> E
    E --> F["Zero-expansion SOP/MVN/PPC: cpp_path_start_weights_batch + p0_weights (src/sops_fast.cpp)"]
    D3 --> F
```

- **Engine-agnostic state ranges and path plan (`R/missing-states-plan.R`)**:
  `markov_is_ocens_call()` and `markov_state_ranges()` parse `Ocens(lo, hi)`
  directly from the formula AST without exporting `Ocens()` or depending on
  `rms` (supporting matching factors or numeric columns with `-Inf`/`Inf` open
  ends). `markov_path_layout()` validates contiguous non-absorbing sets between
  recorded visits, rejects filled-in `p_var` after non-exact visits or missing
  `p_var` after exact visits, enforces constant row weights within each stretch,
  trims uninformative trailing `1..K` steps, and splits every patient's rows
  into observed exact transitions and unobserved/mixed-start stretches.
  `markov_path_plan_design()` deduplicates covariate rows (`x_gap`, `x_prev`
  when additive, and `z_gap`/`step_z_rows` for `non_po` and `bmostr` A3 reuse)
  and attaches stretch multiplicities (`stretch_weight`).
- **Native `engine = "mostr"` C++ kernels (`src/mostr_path_likelihood.h`,
  `src/paths.cpp`, `src/mostr_nonpo.cpp`, `R/missing-states-fit.R`)**:
  - `mostr::paths` (`src/mostr_path_likelihood.h`) evaluates exact order 0, 1,
    and 2 path log-likelihood, score, patient-grouped scores, and Hessian via
    forward-backward recursion across stretches with fixed-chunk deterministic
    OpenMP (`n_threads`, default `1L`, `1T == >1T` bit-exact).
  - `src/paths.cpp` exposes `cpp_path_loglik()`, `cpp_mostr_path_fit()` (single
    row-major conversion, damped Newton with Cholesky + Jacobi abs-eigenvalue
    safeguard, optional `[p x p]` quadratic slope penalty), and
    `cpp_path_start_weights_batch()` (batched OpenMP `order = 0` single
    backward pass computing record-updated starting weights
    $v_{ij}(\theta) \propto w_{ij} L_{ij}(\theta)$ for both pure PO and
    log-spacing `non_po`, with fixed or per-draw prior weights and optional
    per-draw scalar random-effect offsets).
  - `src/mostr_nonpo.cpp` adds optional `NonpoPathData` inside `NonpoModel` plus
    `cpp_mostr_nonpo_path_eval()` and `cpp_mostr_nonpo_path_fit()` sharing
    `fit_nonpo_core()` verbatim (leaving complete-data `cpp_mostr_nonpo_fit()`
    untouched). Supports `n_obs == 0`, exact analytical gradient/Hessian/`J_cluster`
    for both `s()`-only (`q_tot == 0`) and general `non_po` (`q_tot > 0`) via
    deduplicated `Z_npo` 3-pass forward/backward/exact-Hessian recursion with
    deterministic chunked OpenMP, and quasi-REML using
    `n_likelihood_terms = n_obs + m_stretches`.
  - `mostm_fit_mostr_paths()`, `mostm_fit_mostr_nonpo_paths()`, and
    `robcov_mostr_paths()` in `R/missing-states-fit.R` run two-start safeguards
    and compute patient-clustered sandwich / Wood-hybrid covariances directly
    from path scores (`get_vcov_robust()` refuses custom `cluster` on path
    fits). Their set-up fit (carried-forward previous states, used only for
    design columns, knots and starting values) is matched back to the genuine
    observed transitions through an explicit row-position column
    (`.markov_setup_row`, dropped from the stored model data), never through
    row names, which tibble and data.table subsetting renumbers.
    `mostm_path_layout()` drops a declared absorbing state that no row
    reaches (a bootstrap resample without deaths), as the complete-data fit
    does. Fast C++ bootstrap (`R/mostr-bootstrap-fast.R`) is gated off for
    path/start-state fits so resamples run through the full path refitter.
- **Zero-`rms` auto-REML starting-state model (`R/missing-states-start.R`)**:
  `validate_mostm_start_states()` validates `start_states` and `start_formula`
  (baseline, time-invariant covariates). For
  `engine = "mostr"`, `markov_fit_start_weights()` uses closed-form
  Dirichlet(0.5)-smoothed frequencies for `~ 1`, and for covariate or `s()`
  formulas fits a case-weighted proportional-odds model via native
  `cpp_mostr_nonpo_fit()` with `s()` smooth blocks plus a single
  column-SD-standardized REML ridge block across parametric covariates (zero
  penalty on intercepts), eliminating any `rms` or manual penalty dependency.
- **Bayesian `engine = "bmostr"` A3 pure-Stan hybrid HMM & joint
  `start_formula` (`R/bmostr-fit.R`, `R/bmostr-priors.R`, `R/bmostr-ppc.R`)**:
  `bmostr_prepare_path_spec()`, `bmostr_build_a3_plan()`, and
  `bmostr_build_stan_path_model_spec()` generate a mega-vectorized pure-Stan
  hybrid HMM (compiled and run through `stanli` with zero C++ compilation):
  - Block 1 computes lossless `w_obs`-compressed observed-to-observed
    transitions (omitted when `N_obs == 0`).
  - Block 2 computes all transition probabilities outside the loop and runs a
    probability-space active-range forward recursion with zero `exp()` or
    `inv_logit()` calls inside the stretch loop, supporting additive and
    non-additive `yprev` interactions, `s()`, `non_po` (including `~ yprev` and
    `~ s(time)`), arbitrary `absorb` sets, all uncorrelated `bmostr` random
    effects (`(1 | g)`, `(1 | g1 / g2)`, `(1 + x || g)`, `(0 + x | g)`),
    `Ocens()`, `stretch_weight` deduplication, and `sample_prior = "only"`.
  - When `start_states` is supplied, `bmostr_prepare_start_model_data()` embeds
    the starting-state model jointly inside the same Stan model (sufficient-statistic
    multinomial + `pi_start` for `~ 1`; centered Dirichlet `pi_start` +
    `beta_start` + `w_s_start` + vectorized `w_start_mix` for covariates and
    `s()` smooths), exposing `intercept_start`, `b_start`, and `sds_start` in
    `default_priors()` and across `print()`, `summary()`, `as.array()`,
    `posterior`, and `bayesplot`.
  - `posterior_predict()` (`R/bmostr-ppc.R`) draws concrete starting states for
    missing-start profiles from record-updated weights (`re_mode = "fitted"`) or
    prior weights (`re_mode = "marginal"` or supplied `newdata`) and masks
    unobserved or multi-state `Ocens()` visits in `attr(yrep, "y")` while
    carrying forward observed absorbing states.
- **Zero-expansion `t = 0` downstream SOPs (`src/sops_fast.cpp`,
  `R/missing-states-start.R`, `R/bmostr-fit.R`)**:
  Rather than expanding each missing-start patient into `|S|` duplicate
  prediction rows across all `T` visits, `cpp_run_sop_nonpo_batch()` and
  `cpp_run_sop_factorized_batch()` accept optional mixed-start inputs
  (`miss_u_idx`, `X_*_init_mix`, `p0_weights`, `start_state_idx`) that mix
  exact `t = 0 -> 1` transitions across `start_states` in place and then
  propagate one trajectory per unique profile for `t >= 2` (including tile-4 PO
  and real-time `time_benefit` baseline anchors). `markov_prepare_mixed_start_u()`,
  `markov_start_dedup_key()`, `markov_start_updated_weights_batch()`, and
  `bmostr_resolve_mixed_p0_weights()` supply per-draw record-updated weights for
  stored cohorts and prior weights for user-supplied `newdata`, with exact
  `options(mostr.fast_path = FALSE)` pure-R parity.

### Settings

The column names and model settings that the prediction, comparison,
inference and diagnostic code needs travel as one object of class
`markov_settings` (`R/markov-settings.R`), not as separate arguments and
result attributes.

```mermaid
flowchart LR
    A["mostm()"] -->|markov_settings, from_fit| B[(fit attribute markov_settings)]
    B --> C["resolve_markov_settings(model)"]
    P["Plots: also id_var, time_var, p_var, p2_var, y_levels"] -.->|checked against the fit| C
    C --> E["internal functions: settings argument"]
    E --> F[(result attribute settings)]
    F --> G["markov_result_settings(): inference, replays, interpolation"]
```

- Fields: `engine`, `id_var`, `time_var`, `p_var`, `p2_var`, `order` (1 or
  2, from `p2_var`), `y_levels`, `absorb`, `gap_var`, `first_followup_time`,
  and `from_fit`, the names of the fields the fit fixes. `markov_settings()`
  is the one constructor and validates the column names (single non-empty
  strings, `p2_var` different from `p_var`);
  `markov_settings_update()` replaces fields and validates again, for example
  for the states present in a bootstrap resample.
- Built once: `mostm()` stores the settings of every fit, including
  coefficient-only bootstrap refits, with `markov_set_settings()` in the
  `markov_settings` attribute. `engine`, `id_var`, `time_var`, `p_var`,
  `p2_var`, `y_levels` (`markov_model_ylevels()` of the engine fit), `absorb`
  and `gap_var` are fixed. `robcov_vglm()` and derived models
  (`bootstrap_refit_model()`,
  `update_bootstrap_model()`) copy them through `markov_inherit_engine()`.
  `markov_model_settings()` reads them, from the inner `vglm_fit` when needed.
  The hand-made fits of the tests record settings the same way:
  `with_fit_settings()` in `tests/testthat/helper-mocks.R` attaches a
  `markov_settings` object with every field fixed, and `fake_blrm()` and the
  test models given a `markov_engine` attribute by hand use it, with
  `p2_var`, other column names, or other state labels where a test needs
  them. Objects without stored settings get settings built from their
  `markov_engine` and `markov_id_var` records and the default column names,
  with nothing fixed.
- The prediction functions (`sops()`, `avg_sops()`, `state_time()`,
  `avg_state_time()`, `comparisons()`, `avg_comparisons()`, `soprob_markov()`,
  and `plot_lp_difference()`) have no `id_var`, `time_var`, `p_var`, `p2_var`,
  `y_levels`, `absorb`, `gap_var` or `time_covariates` argument: the columns,
  the Markov order, the states, the absorbing states and the gap column come
  from the fit only, so a second-order fit always predicts with the
  second-order recursion. Each calls `resolve_markov_settings(model)` once.
  Their `...` would swallow a removed argument silently, so each first calls
  `stop_removed_fit_arguments(...)` (`R/markov-settings.R`), which names the
  argument and says that the fit records it (for `time_covariates`, that it
  was removed and time terms go inline in the formula); `plot_lp_difference()` has no `...`, so R refuses the argument
  itself. The `state` column of their results takes the type of the fit's
  state labels. A fit without state labels stops with
  `stop_no_fitted_states()`.
- The diagnostic plots that also take observed data (`plot_transitions()`,
  `plot_correlation()` and `plot_variogram()`, through
  `plot_markov_settings()` in `R/markov-plot-helpers.R`) keep the five
  column and state arguments, because for a data frame nothing else names the
  columns; they lost `absorb`, `gap_var` and `time_covariates`, which only
  their model-based recursions used and which now come from the fit; they
  build settings with `markov_settings()` and the defaults. For a fit they
  pass them to `resolve_markov_settings()`, where `NULL` means the fit's value
  and a supplied value of a fixed field must agree, or
  `stop_setting_contradicts_fit()` (or `stop_y_levels_contradict_fit()`, which
  compares state labels and also refuses a different number of states)
  stops. A supplied `y_levels` that agrees is kept. For a first-order fit,
  `p2_var` is refused with advice to refit with `mostm(..., p2_var = )`.
- Internal functions take the `settings` argument instead of the separate
  names: `sops_impl()`, `avg_sops_impl()` (which the public pairs and every
  replay, `avg_comparison_replay_avg_sops()`, call after resolving),
  `sops_blrm()`, `avg_sops_blrm()`, `predict_markov_sops()` (the internal
  form of `soprob_markov()`, used by every package caller),
  `soprob_markov_r_engine()`, `compile_sop_execution_plan()`,
  `markov_msm_build()`, `assign_sop_visit()`,
  `stop_absorbing_start()`, `resolve_markov_source_data()`,
  `resolve_prediction_variables()`, `resolve_comparison_variables()`,
  `match_previous_state_variables()`, `warn_skipped_sop_visits()`,
  `avg_comparison_setup()` (whose setup list carries `settings`), and the
  diagnostic internals (`markov_transition_trace()`,
  `plot_transition_model_setup()`, `plot_correlation_model_data()` and their
  helpers).
- Results store the call's settings in one `settings` attribute
  (`set_sops_attrs()`, `set_avg_comparison_attrs()`), and
  `markov_result_settings()` reads it back. `call_args` holds only the
  resolved `times` and, for `blrm`, the posterior options, and `avg_args` no
  longer holds `id_var`. Inference, replays, interpolation and the time
  summaries read the stored settings, so they predict with exactly the
  columns and states of the original call.

### Requested visit times

The recursion takes one transition per value of `times`, in the order given:
each value sets the time variable for that step, and so every inline time
term of the formula, and, for a fit with `gap_var`, the elapsed gap is the
difference from the previous value (`assign_sop_visit()` and
`assign_sop_gap()` in `R/sops-backends.R`). The first transition's gap is
the first requested time itself, the time since time 0, also when supplied
`newdata` starts at a later visit; `?mostm` and `?sops` document this rule.
There is no lookup table of visit-specific columns any more
(`time_covariates` was removed on 2026-11-13; see `dev/decisions.md`), and
`mostm()` accepts `gap_var` only with numeric time. A request that leaves
out visits therefore relabels later transitions rather than skipping time.

Because the recursion sets the time column and the `gap_var` column at every
visit, `variables` cannot set them. `stop_visit_columns_in_variables()` in
`R/sops-comparisons-setup.R`, called by `resolve_prediction_variables()` and
`resolve_comparison_variables()` before bare names are turned into values,
refuses both in the six SOP, time and comparison functions.
`plot_lp_difference()` and `plot_transitions()` do not use these resolvers
and call it directly, with wording for plots (`plot_transitions()` in
`plot_transitions_model_data()`). `plot_lp_difference()` also refuses the
`p_var` column, because `plot_lp_grid()` sets it to each panel's previous
state; `plot_transitions()` accepts it, since there it is the starting
state.

`warn_skipped_sop_visits()` in `R/sops-times.R` compares the requested times
with the fitted visit schedule: the fitted levels for factor time
(`get_time_info()`), or the distinct values of the time variable in the stored
refit data (`markov_model_refit_data()`) for numeric time. It signals a warning
of class `mostr_warning_skipped_visits` when the times are not increasing,
start before the first follow-up visit of the stored starting profiles, or
leave out fitted visits between the starting visit and the last requested
time. The starting visit is the stored `first_followup_time` when `newdata` is
omitted and the first requested visit when `newdata` is supplied, because
supplied rows may hold the state before a later visit. There is no check for a
fit with `gap_var`, when the schedule is unknown, or when requested times
inside the schedule's range are not fitted visits; times after the last fitted
visit are allowed.

The check runs once per user call. `sops()` and `avg_sops()` call it, and
`avg_state_time()` and the `"sop"` and `"time_in_state"` estimands of
`avg_comparisons()` reach it through `avg_sops()`. The `"time_benefit"`
estimand of `avg_comparisons()`, `comparisons()`, and `state_time()` call it
directly, with the caller's data and `newdata_supplied` from
`avg_comparison_setup()`, because their internal `sops()` call receives the
counterfactual or stacked prediction rows as `newdata`. That inner check would
treat the stored starting profiles as supplied rows and accept `times` that
begin after the first follow-up visit. `comparisons()` and `state_time()` hand
`by` averages to `avg_comparisons()` and `avg_state_time()` before the check,
so it still runs once. Internal `sops()` calls and inference replays
(`avg_comparison_replay_avg_sops(warn_skipped_visits = FALSE)`, which
`replay_result_avg_sops()` calls with the arguments stored on an
`avg_comparisons()` or `avg_state_time()` result, for every inference method)
run inside
`muffle_skipped_sop_visits()`. The per-profile intervals
(`inferences_profile_results()`, `inferences_delta_profile_results()`) call
`soprob_markov()` or the native recursion without going through `sops()`, so
`inferences()` never repeats the warning. `soprob_markov()` does not check.

The model-based diagnostic plots never call `sops()` and never warn. They
fill in the visits that sparse plot times leave out:
`plot_transition_model_setup()` in `R/diagnostic-data.R` calls
`complete_plot_recursion_times()` in `R/markov-plot-helpers.R`, which builds
the recursion schedule from the fit's own visits, the same ones the check
above reads:

- Factor time (`complete_plot_factor_times()`): fill the levels from the
  start to the last requested level.
- Numeric time without `gap_var` (`complete_plot_numeric_times()`): take the
  fitted visits from `numeric_sop_visit_schedule()` and fill them from the
  start to the last requested time. Keep requested times outside the fitted
  range as given.
- Numeric time with `gap_var`: use the sorted requested times.
- Character time: use the requested times in the order given.
- A fit without stored numeric visits: use the requested times, unfilled.

The start is the first follow-up visit for stored profiles
(`stored_sop_start_position()`) and the first requested time for supplied
`newdata`. A numeric time between two fitted visits is refused, because it
would add a transition. For stored profiles, a time before the first
follow-up visit is also refused (`stop_plot_times_before_first_followup()`).
The plots then show only the requested times (`plot_indices`). Issue #51
records the old rule, which filled in every whole number from 1.

### Starting states

A patient cannot start in an absorbing state. When the fit records absorbing
states (`mostm(absorb = )`, which also refuses fitted rows that start in
one), `stop_absorbing_start()` in `R/sops-dispatch.R` refuses starting rows whose
previous state (`p_var`) is absorbing and, for second-order calls, rows whose
state two visits back (`p2_var`) is absorbing, an impossible history. It
compares state labels (`as_state_labels()`), so factor, character, and numeric
previous-state columns behave alike, and checks `p_var` before `p2_var`. The
error names the column, the absorbing state, and how many rows are affected.

It runs at two places, before anything is predicted:

- `resolve_markov_source_data()` in `R/markov-model-data.R`, which every public
  SOP call passes through: `sops()` and `avg_sops()` directly, and
  `comparisons()`, `avg_comparisons()`, `state_time()`, and `avg_state_time()`
  through `avg_comparison_setup()` or `avg_sops()`. Here the rows are the
  user's profiles, before `variables` stacks copies of them, so the count is
  of patients. Supplied `newdata` and the starting profiles stored by `mostm()`
  get different advice; the latter lists the patient IDs.
- `soprob_markov()`, for direct calls, internal callers such as inference
  replays, and `variables` that set the previous state to an absorbing state.
  Its rows are prediction rows, which may hold several copies of a profile.

Plans compiled without `soprob_markov()` (the delta-method and per-profile
inference paths) start from the prediction rows of a result that already
passed the check. The engines therefore have no special case for an absorbing
start: the first-order recursion predicts the first visit from the starting
row, and the second-order engines (`soprob_markov_second_order_run()` in
`R/sops-engine.R`, `run_second_order_execution_plan()` in
`R/sops-execution-plan.R`, and the test reference
`reference_second_order_plan_sops()`) put each patient's predicted first-visit
probabilities next to their most recent starting state. Before the check, a
first-order start in an absorbing state was predicted from a previous state the
model never saw, and the second-order engines kept such a patient in the
absorbing state.

### Prediction rows

Rows enter the engines through `prepare_prediction_rows()` in
`R/sops-dispatch.R`, called by `predict_markov_sops()` (every SOP route:
the public SOP, time and comparison functions, `soprob_markov()`, and the
bootstrap, draw and comparison replays) and by `compile_sop_execution_plan()`
when the inference paths call it directly on the rows of an earlier result
(`predict_markov_sops()` passes it rows that are already prepared, with
`rows_prepared = TRUE`). It runs after `stop_absorbing_start()` and after
`variables` has set its columns, so a column that `variables` sets may be
missing in `newdata`. It does two things:

- `stop_missing_predictors()` refuses missing values in the columns the
  fitted formula uses (`markov_model_variables()`), naming each column and
  counting its prediction rows. The time, gap and ID columns and the variable
  in a blrm `cluster()` are left out: the recursion sets the first two at
  every visit, and the other two only look up blrm random effects, where a
  missing value is an error when `include_re = TRUE`. Columns the model does
  not use are not checked, and
  nor is a model whose columns cannot be read. `plot_lp_difference()` runs
  the same check on its `profile`, leaving out the columns its grid sets.
- `normalize_prediction_states()` puts `p_var` and `p2_var` in the form the
  model reads them (`fitted_state_values()` in `R/sops-backends.R`): a factor
  with the fitted levels in fitted order (`get_model_factor_levels()`, which
  reads orm and blrm levels only for categorical terms, because
  `Design$parms` also holds the knots of terms such as `rcs(yprev, 4)`), or
  numbers when the model reads the column as a number, whatever the type or
  levels of the user's column. Values that are not fitted states are refused,
  naming the column. The recursion builds the previous states of later visits
  with the type and levels of these starting rows
  (`make_previous_state_column()`), so before this a factor with only the
  profiles' own states turned the other states into NA.

Only the rows handed to the engines are converted; the profile columns copied
into results keep the user's types. vglm designs are built by
`vglm_prediction_design()`, with `na.action = na.pass` and an error for a
missing value in the design, because `stats::model.matrix()` on a data frame
drops such rows and the remaining probabilities would be matched to the
wrong profiles. Before the model frame is built, every column the fit used as
a factor (named in `model@xlevels`) becomes a factor with the fitted levels
(`normalize_vglm_prediction_data()`), as `normalize_orm_prediction_data()`
does for orm through `orm_model_matrix()`; both share
`factors_with_fitted_levels()`, which refuses values outside the fitted
levels, naming the column. `stats::model.frame()` leaves a numeric column
numeric, and `model.matrix()` then stopped with "contrasts apply only to
factors" (#44). `get_time_info()` takes the fitted time levels whenever the
model has factor time, whatever the type of the time column in the prediction
rows, so requested `times` are checked against those levels.

### Crossed thresholds

In a partial proportional-odds model (`"vglm"` with `parallel = FALSE ~ ...`,
or `"blrm"` with `ppo`) the cut-points move with the non-proportional
predictors, so for some covariate values two of them can cross. The cumulative
probabilities P(Y >= k) then stop decreasing in k and a category probability
is negative. SOPs are not defined there, so every route that turns linear
predictors into category probabilities stops with a classed
`mostr_crossed_thresholds` error; none clips and rescales.

For `"blrm"`, `predict_blrm_response_markov()` (`R/sops-backends.R`) adds
the `ppo` linear predictor times a score at each cut-point "y >= state j",
j = 2..k. `blrm_cppo_scores()` computes the scores as rmsb fits them: one
call `cppo(ylevels)` on all states, keeping elements 2..k. Calling `cppo` on
one state at a time, or `rmsb::predict.blrm()`'s `cppo(ylevels[-1])`, gives
other scores when a state's score depends on the other states (for example
`cppo = rank`); on a real 10-state fit, only `cppo(ylevels)[-1]` reproduced
Stan's log-likelihood (to 5e-14). A `cppo` that does not return one finite
number for each state is refused (issue #46).

The tolerance is `crossed_threshold_tolerance()` = 1e-10 in
`R/sops-crossed-thresholds.R`, mirrored by `kCrossedTolerance` in
`src/sops.cpp` and already used by the analytical recursion
(`delta_category_probabilities()` in `src/sops.cpp`). Rounding in a
difference of two logistic values is of order 1e-16, so values in
[-1e-10, 0) are rounding: they are set to zero and the row is rescaled, as
before. Anything lower is a crossing.

Where the check lives:

- Probability-returning code keeps crossed values for the caller:
  `lp_to_probs()` (fast-path first visit, second-order plans, `"orm"`
  reference predictions) clips only rounding negatives;
  `cpp_blrm_probabilities()` returns crossed rows raw; VGAM's own prediction
  (`predict_vglm_response_markov()`) never clipped. The callers run
  `check_crossed_thresholds()` next to `check_transition_probabilities()`:
  `markov_msm_run()`, `run_second_order_execution_plan()`,
  `soprob_markov_r_engine()` and its second-order run, and the transition
  trace in `R/diagnostic-trace.R`. Prediction rows stack the profiles once per
  previous state (or pair), so row r is profile (r - 1) %% n + 1; posterior
  arrays also give the number of draws.
- The number of states in `y_levels` must be one more than the fit's
  cut-points. `validate_sop_state_count()` in `R/sops-execution-plan.R`
  checks this on the compiled path (through
  `validate_sop_threshold_count()`) and at the start of
  `soprob_markov_r_engine()`, whose cut-point count comes from
  `fitted_threshold_count()` (vglm constraint-matrix rows, `non.slopes` for
  orm and blrm). Without it the R engine recycled the first visit's
  probabilities over the wrong number of states (#54).
- The update kernels that never return probabilities
  (`cpp_markov_update_logits()`, `cpp_markov_update_po()`,
  `cpp_markov_update_second_order_po()`) check every row, including previous
  states with no probability at that visit, and mark their output with
  `crossed_profiles` and `minimum_probability` attributes;
  `check_native_crossed_thresholds()` in the `R/sops-native.R` wrappers turns
  the mark into the error.
- The analytical recursion reports crossing through its status code
  (`mostr_delta_crossed_probabilities`); point estimates are computed first
  with the same coefficients, so users meet the error above first.

The message names the number of profiles, the time of the first visit where
the cut-points cross, the lowest probability, and the number of posterior
draws for `blrm`. Simulation and bootstrap loops otherwise turn a failed draw
into a warning and drop it; their error handlers call
`rethrow_crossed_thresholds()` first, and the drivers
(`apply_sop_simulation_draws()`, `apply_to_bootstrap()`,
`apply_to_fwb_bootstrap()`) record each crossed draw with
`run_draw_recording_crossings()` and stop afterwards with
`stop_crossed_threshold_draws()`, which counts the affected draws or samples.

The test-only reference `reference_checked_probabilities()` in
`tests/testthat/helper-sops-native-reference.R` follows the same rule, and
`reference_posterior_probabilities()` describes the raw rows of the blrm
kernel. `tests/testthat/test-sops-crossed-thresholds.R` covers the public
calls, the R engine (`soprob_markov_r_engine()`), the tolerance, MVN and bootstrap inference, and a
hand-made `blrm` fit with a non-proportional effect of time.

### Average time in states

`avg_state_time()` builds average SOPs and reduces selected states over the
requested visits. Its `state_sets` convention matches average comparisons:
separate states by default, one pooled vector, or a named list. The result has `estimate` and
`state_set`, plus counterfactual/grouping columns, but no SOP-scale time column.
It therefore has its own class rather than inheriting from `markov_avg_sops`.
Stored `avg_args`, `time_args`, and model/data metadata allow inference to replay
the same prediction cohort without retaining a duplicate nested SOP object.
Argument checks that do not need predictions (duplicate `times`, `state_sets`
structure via `validate_avg_time_state_sets()`, reserved output names, and
`baseline_time` without `time_map`) run before the average SOPs are predicted;
only the check that states exist in the model's levels runs afterwards.

Both `avg_sops()` and `avg_state_time()` accept `variables = NULL` for averages under
observed covariates. `create_counterfactual_grid()` represents this as one row
with no columns; the existing cohort expansion and marginalization then operate
on one unchanged cohort. Prediction, simulation, bootstrap, and analytical
replay all use that same grid contract. Subgroups still use `by`.

`reduce_state_time_df()` is shared with time-in-state comparisons. Visit-scale
totals sum probabilities; mapped real-time totals use linear interpolation and
trapezoidal integration. With omitted `target_times`,
`comparison_real_time_target_times()` builds the grid as `baseline_time`
followed by the mapped visit times (visit times only when
`baseline_time = NULL`); average times, all real-time average comparisons,
tidy-SOP `time_in_state()`, and `delta_real_time_weights()` share this default so point, draw, and analytical
totals cover the same period.
`validate_interpolation_baseline_time()` (`R/sops-interpolate.R`) checks
`baseline_time` for `interpolate_sops()` and for the compiled time-benefit
spec `build_tb_rt_spec()`, so both paths refuse a non-scalar, non-finite or
non-numeric value and one at or after the first mapped visit with the same
message.
Simulation, bootstrap, and posterior inference reduce each draw before computing
time-total summaries. `summarize_comparison_draws()` keeps groups in their
first-appearance order, and `avg_state_time()` additionally joins posterior summaries
onto the point reduction so posterior rows follow `state_sets` order. Score and refit bootstrap retain their draw-specific
baseline anchors until interpolation; posterior medians summarize reduced draws.
Only reduced draws are retained on average-time results.
Draw-based Wald intervals are centered on the point estimate from the same
reduction, never on the draw mean: every caller of `compute_ci_from_draws()`,
including `interpolate_sops()` and SOP and time-in-state comparisons reduced
from average SOPs, passes its point estimates as `point_estimates`.

`R/sops-delta-avg-time.R` propagates weighted sums of the original SOP coefficient
derivatives or patient contributions using the shared analytical operators.
`delta_real_time_weights()` returns visit and baseline weights. The baseline
contributes no coefficient derivative under conditional variance; unconditional
variance adds each aligned patient's starting-state deviation times the baseline
weight before forming covariance. This preserves baseline/follow-up covariance.
Average comparisons cancel the shared observed baseline only when their
scenarios do not set the starting state. When `variables` sets `p_var`,
`state_distribution_anchor()` (`R/sops-interpolate.R`) makes each scenario's
anchor a point mass at the set state, for point estimates and for every draw
path that builds anchors from it. The analytical average-time and comparison
operators then add the baseline weight times that constant anchor (which
differs between compared starting states) before checking stored estimates.
Because a set starting state has no sampling distribution in the observed
cohort, `sets_starting_state()` makes `delta_resolve_vcov()` reject
unconditional variance and `inferences_impl()` reject bootstrap and FWB for
such averages; conditional delta and MVN remain
available. Only `p_var` defines the anchor; `p2_var` does not. A scenario
that sets `p2_var` still fixes every patient's history, so
`sets_starting_state()` treats it like one that sets `p_var` and the same
methods are refused.
Time inference uses Wald intervals and the existing memory guards and covariance
accessors; it does not modify the native recursion or infer uncertainty by
interpolating standard errors. Fresh replay replaces previous uncertainty
metadata when callers change inference methods.

### Per-profile results and `by`

Each summary comes in a pair, following the marginaleffects package: a
per-profile function and its average, `sops()`/`avg_sops()`,
`state_time()`/`avg_state_time()`, and `comparisons()`/`avg_comparisons()`.
All six read `by` the same way (`resolve_by_choice()` in
`R/sops-result-helpers.R`): `TRUE` averages over all profiles, a character
vector averages within groups (`character(0)`, no groups, is the overall
average), and `FALSE` or `NULL` keeps one row per profile. The pairs differ
only in their default (`FALSE` for the per-profile function, `TRUE` for the
average), and each function hands the other case to its partner, for example
`sops(by = "x")` returns `avg_sops(by = "x")` and `avg_state_time(by = FALSE)`
returns `state_time()`. Hand-offs between the time functions pass
`baseline_time` only when the caller supplied it, because supplying it without
`time_map` is an error.

Internally, averaged results still store `by = NULL` for the overall average
(`avg_args$by`), and the averaging code is unchanged. Every internal replay of
average SOPs goes through `avg_comparison_replay_avg_sops()`, which passes
`by %||% TRUE` so it keeps getting averages.

`by` groups use each profile's observed values. A column that `variables`
sets holds the set value in the averaged SOPs, so for `avg_sops()` and
`avg_state_time()` a `by` naming such a variable would need the same column
for two meanings; `stop_by_names_set_variable()` refuses it and tells the user
to group by a copy of the column. `avg_comparisons()` (and `comparisons(by =)`,
which hands off to it) does group by the observed value of the compared
variable. Time benefit groups the paired per-profile values on the
pre-counterfactual profiles (`average_profile_values()`), so it reads `by` as
given. SOP and time-in-state comparisons are reduced from averaged SOPs, so
`avg_comparisons()` replaces the compared variable in `by` with an internal
observed copy, `observed_by()` and `observed_by_column()`
(`.mostr_observed_<variable>`), before replaying `avg_sops()`; that internal
`by` is what `avg_args$by` stores, so every replay groups the same way.
`create_counterfactual_data(by = )` copies the observed value into that
column before setting the variable, which covers `avg_sops()`, the MVN draws
(`inferences_simulation()`), and the bootstrap and FWB
refits (`inferences_bootstrap_sops_fwb()`, whose `check_bootstrap_by_groups()`
labels the copy by its variable's name). `empirical_baseline_anchor_from_data()`
adds the copy to the baseline rows with `add_observed_by_columns()`, so with
`time_map` each observed group starts from its own starting-state
distribution. `avg_comparison_from_avg_sops()` renames the copy to the
variable's name with `restore_observed_by_names()` once the contrasts have
replaced the set values, in the estimates and in the stored draws. Ratios
stay ratios of each group's averaged summaries. The delta method still
refuses any `by` (`delta_validate_comparison_scope()` in
`R/sops-delta-comparisons.R`).

`avg_sops_impl()` removes `time` and `state` from `by` and refuses
`estimate` (`resolve_sops_output_by()` in `R/sops-api.R`); time benefit
refuses `estimate` in `avg_comparison_time_benefit_point()`. The reference
path averages per-patient rows whose `time` and `state` columns hold the visit
and the state, not data columns of these names, so grouping by them changes
nothing. The compiled path groups baseline profiles and would label every row
with a profile's baseline value, so the names are removed before either path
runs. As a result `avg_state_time(by = "time")` gives the totals over all
visits. A data column named `time`, `state` or `estimate` needs another name
to be used for grouping.

A `by` column may name any column of the averaged profiles, whether the model
uses it or not, but it must have no missing values among them, because a
profile without a group would be dropped from every average.
`stop_missing_by_values()` (`R/sops-result-helpers.R`) refuses such a column,
naming it (`observed_by_label()` turns an internal observed copy back into the
user's name) and counting the affected profiles out of all averaged profiles.
It runs where the averaged profiles are resolved, before any prediction: in
`avg_sops()`, which also serves `avg_state_time()`, the SOP and time-in-state
estimands of `avg_comparisons()`, and the `by` hand-offs of `sops()`,
`state_time()`, and `comparisons()`; and in `avg_comparison_setup()` for time
benefit. Only those profiles are checked, `newdata` or the starting profiles
from `resolve_markov_prediction_data()`, so a missing value at a later visit
of the fitted data does not matter. In `avg_sops()` and `avg_state_time()`,
`stop_by_names_set_variable()` runs first. Because the user's call refuses missing groups up front, inference
replays and bootstrap refits only see complete `by` values: resamples draw
from those same patients, and the omission of missing keys by the grouping
helpers below never drops a profile from an average.

`inferences_simulation()` (`R/sops-inference.R`), `inferences_avg_time()` (`R/sops-avg-time.R`), `inferences_avg_comparisons_linear()` and `inferences_avg_comparisons_time_benefit_simulation()` (`R/sops-comparisons-inference.R`), and `comparison_simulation_draws()` (`R/sops-comparisons-individual-inference.R`) draw `beta_draws` with `generate_sop_coefficient_draws()` (so the RNG stream is identical regardless of execution path, with `.Random.seed` snapshot/restore on any post-draw fallback) and dispatch first-order `mostr_fit`, `orm`, and `vglm` fits (both full and partial proportional odds) to `R/sops-mvn-fast.R` when `mostr_use_fast_path()` is `TRUE`. For `avg_state_time()` and linear `avg_comparisons(estimand = "sop" | "time_in_state")`, `inferences_mvn_avg_state_time_fast()` and `inferences_mvn_avg_comparisons_linear_fast()` call `inferences_simulation_fast(..., return_matrix_only = TRUE)` and reduce the compact `[D x (G * T * K)]` draw matrix directly in matrix form (`draw_mat %*% W_op` with real-time trapezoidal weights and baseline-anchor offsets when `time_map` is supplied, plus pairwise `difference`/`ratio` contrasts) before summarizing in C++, avoiding materialization of any `[D * G * T * K]` intermediate `avg_sops` data frame. `beta_draws_to_factorized_coefs()` maps raw coefficient draws once (directly for `mostr_fit` and `orm`, or via `get_effective_coef_map()` for `vglm`) and evaluates all draws in one OpenMP-parallel `cpp_run_sop_factorized_batch()` call (`workers = NULL` or `1` runs strictly single-threaded via `mostr_resolve_threads()` in `R/mostr-options.R`; `workers > 1` uses up to `workers` OpenMP threads clamped by `OMP_NUM_THREADS` / `OMP_THREAD_LIMIT` without spawning R workers). Any draw with crossed thresholds or numerical failure falls back to the reference per-draw simulation loop to preserve exact error counts and diagnostics. Setting `options(mostr.fast_path = FALSE)` bypasses `R/sops-factorized.R`, `R/sops-mvn-fast.R`, `R/sops-bootstrap-batch.R`, `R/mostr-bootstrap-fast.R`, row compression in `R/mostr-fit.R`, and the C++ `cpp_dedup_profiles()` / `cpp_summarize_draw_matrix()` fast paths in `R/sops-comparisons-reduce.R` and `R/sops-draws.R`, reverting 100% of calculations to the standard reference paths. Parallel R workers (`apply_to_bootstrap()`, `apply_to_fwb_bootstrap()`, `apply_sop_simulation_draws()`) force `options(mostr.threads = 1L)` inside each worker so nested OpenMP parallelism never occurs.

Grouping therefore exists only on averaged results, in `avg_args$by`. A
`markov_sops` result always has one row per profile, time, and state, and
stores no `by` attribute or `call_args$by`. The code that reads it assumes
this: `sops()` and `sops_blrm()` (`R/sops-api.R`) and
`array_to_df_individual()` (`R/sops-result-helpers.R`) build per-profile rows
only; `inferences_simulation()` (`R/sops-inference.R`) and
`inferences_bootstrap_sops_fwb()` (`R/sops-bootstrap-inference.R`) match draws
to rows by `rowid`, `time`, and `state`, attach FWB patient weights for stored
profiles, and build no baseline-anchor draws, because each profile's anchor is
its own fixed starting state. MVN draws (`generate_sop_coefficient_draws()` in
`R/sops-inference-draws.R`) carry no patient weights.
In `R/sops-interpolate.R`, `empirical_baseline_anchor()` anchors per-profile
SOPs at each row's `p_var` value and errors if that column is missing, while
`empirical_baseline_anchor_from_data()` and `baseline_rows_for_anchor()` serve
averaged results, reading their scenarios and groups from `avg_args`.
The fitted states (`y_levels`) are the outcome levels, so a starting state
that never occurs as an outcome is not among them (#50). With
`baseline_time`, `real_time_anchor_states()` builds the anchor's states from
the fitted states plus every starting state of `x`'s `p_var` column, of the
stored baseline rows and of a resample's baseline. It places each extra state
by the `p_var` factor levels, or after the fitted states.
`add_zero_state_rows()` gives such a state probability 0 at every visit of
every series, for the estimates and for the draws in
`interpolate_sop_draws()`, so interpolated probabilities sum to one and
`normalize_interpolated_sops()` does not rescale them. A bootstrap resample
without such a starter still gets its anchor row with share 0, because the
default states include the full-sample starting states.
`summary_state_labels()` is the set that `state_sets` may name: the fitted
states for visit summaries, `estimand = "sop"` and `baseline_time = NULL`,
and the anchor states for real-time totals. The analytical operators need no
change: their baseline terms already use `starting_state %in% states`.

`interpolate_sops()` and tidy-SOP `time_in_state()` group by every column
other than `time`, `state`, the measures (`sop_measure_cols()`), the null-test
columns (`sop_test_cols()`), and draw weights, because those columns are the
profile, scenario, and draw identifiers. Two rules keep one group per series:

- A missing identifier, such as a profile column the model does not use, is an
  ordinary key value. These paths call `split_key(keep_na = TRUE)`,
  `aggregate_value(keep_na_groups = TRUE)`, and
  `compute_ci_from_draws(keep_na_groups = TRUE)`; all three default to
  omitting missing keys, which the comparison reductions and `by` averages
  keep; `by` averages never meet a missing key, because
  `stop_missing_by_values()` refuses it first.
- The null tests from `inferences(null = )` are never keys.
  `interpolate_sops()` removes them before interpolating and recomputes them
  with `add_null_test()` from the interpolated estimates against the stored
  `null`; `time_in_state()` drops them, because a null for probabilities
  does not apply to a total time.

On delta SOPs (`markov_sops` or `markov_avg_sops` from
`inferences(method = "delta")`), `time_in_state_delta()` keeps the uncertainty.
Each total is a weighted sum of SOP rows (visit weights, or trapezoid weights
from `delta_real_time_weights()` with `time_map`) plus a starting-state term, so
its delta-method variance follows from what the result stores:
`delta_propagate_comparison_state()`, shared with `avg_comparisons()`, applies
the weights to how each SOP changes with each coefficient (conditional
variance) and to the patient influence values (unconditional variance), and the
starting-state term adds each patient's influence as in
`inferences_delta_avg_time()`. No covariance for every pair of SOPs is formed.
Rows are matched to the stored derivatives by row key (`delta_row_key()`, one
string per row from the result's columns other than the inference columns; a
matrix column contributes its columns pasted together), and the weights must
reproduce the reported totals. Delta SOPs already passed through
`interpolate_sops()` are refused.

`vcov()` and the internal `get_jacobian()` (`R/sops-delta-accessors.R`) match
rows the same way. Base R `[` keeps the `"analytical"` attribute when rows are
filtered or sorted, so `delta_current_rows()` rebuilds each current row's key
from the stored key column names (`names(analytical$row_keys)`) and maps it to
its stored row; `delta_resolve_rows()` then reads `rows` relative to the
object as passed. Repeated rows map to the same stored row, and rows without a
stored match (edited key columns, rows from another result) are refused (#43).

`inferences_impl()` refuses any `markov_interpolated_sops` input, for every
method. Interpolation keeps the `markov_sops` or `markov_avg_sops` class, but
inference replays the visit SOPs and matches their draws or derivatives to
the rows by `time`, which interpolation has moved to the real-time scale.
Inference therefore runs on visit SOPs only, and `interpolate_sops()`
interpolates its draws afterwards (#58).

Other tidy SOPs get the limits of their totals from stored draws
(`time_in_state_tidy_inference()` reduces each draw and calls
`compute_ci_from_draws()`). For posterior SOPs it instead takes the total and
its limits from `summarize_comparison_draws()` over the draw totals, so a
posterior-median total is the median of the totals, as in `avg_state_time()`,
not the sum of visit-wise medians. Likewise `interpolate_sops()` sets the
estimate of posterior SOPs with draws to the posterior mean or median of the
interpolated draws (`interpolated_ci_from_draws(posterior_summary = )`), and
never renormalises posterior medians, which need not sum to one.
`avg_time_from_sops()` stores the follow-up length (number of visits, or the
span of the real-time grid) in `attr(x, "follow_up")`;
`plot_time(scale = "proportion")` divides by it, falling back to the sum of
the plotted totals for results without it. SOPs with `conf.low`, `conf.high`, or `std.error`
but no draw table (`sop_has_draw_table()`), such as posterior SOPs with
`return_draws = FALSE` or SOPs from `inferences(return_draws = FALSE)`, go
through `time_in_state_without_draws()`: the totals keep those columns as `NA`
and a warning names `return_draws = TRUE`, because limits of a sum cannot be
computed from the limits of its terms. With `time_map`, such SOPs lose their
interval columns (`sop_point_estimates()`) before `interpolate_sops()`, so its
warning about interpolating interval endpoints is not raised for values that
would be discarded.

`sops(variables = ...)` predicts each profile once per combination of values,
as marginaleffects' `predictions()`: `stack_prediction_profiles()` stacks the
copies, renumbers `rowid` over them, and records the profile in `rowidcf`.
FWB draw weights are drawn and validated on one row per patient
(`prediction_weight_profiles()`) and given to every copy by `rowidcf`.

Bare variable names are resolved before other validation, with values read
from the model's stored refit data, or `newdata` when there is none
(`bare_variable_data()`). `bare_variable_values()` chooses observed factor
levels in level order, sorted character values, `FALSE`/`TRUE`, or `0`/`1`.
For other numeric variables, predictions (`resolve_prediction_variables()`,
used by `sops()`, `avg_sops()`, `state_time()`, and `avg_state_time()`) use
the five-number summary, as `predictions()` does, while comparisons
(`resolve_comparison_variables()`) stop: marginaleffects' default for them,
each row's value plus one, is not a comparison of fixed values. Inference
replays use the resolved list stored in `avg_args$variables`.

Both resolvers then pass the list to `match_previous_state_variables()`,
which treats values of the previous-state columns (`p_var`, and `p2_var` for
second-order models) as state labels: `2`, `2L` and `"2"` all mean state
`"2"`, and a value that matches no state (`markov_model_ylevels()`) is an
error naming the column and the states. Matched values are converted once,
here, to the column's type in the model's refit data (else `newdata`, else
the stored starting profiles; `previous_state_prototype()`): a factor with
the fitted levels, plus any matched state missing from them, such as an
absorbing state no transition starts from, so `stop_absorbing_start()` can
still refuse it; or a number. Every later route (native engine, reference
engine, delta, mvn, bootstrap, stored results) sees the converted values.

### Comparisons and times for each profile

`comparisons()` (`R/sops-comparisons-individual.R`) returns one comparison per
prediction profile, and `state_time()` (`R/sops-state-time.R`) one total per
profile, value of `variables`, and state set. Both share the machinery below;
they differ in how `profile_array_reducer()` reduces the array of SOPs:
`individual_comparisons_from_array()` contrasts scenarios, and
`individual_times_from_array()` totals each scenario. Averaged comparison
ratios remain ratios of averaged summaries.

```mermaid
flowchart TD
    A[comparisons / state_time] --> B[avg_comparison_setup: one copy of the profiles per value]
    B --> C[sops on the stacked copies]
    C --> D{time_map and a time total?}
    D -- yes --> E[interpolate_sops]
    D -- no --> F[counterfactual_array_from_tidy]
    E --> F
    F --> G[profile_array_reducer: contrasts or totals]
    G --> H[add_profile_columns]
    H --> I[set_avg_comparison_attrs, class markov_comparisons or markov_state_time]
```

- Argument checks, including `profile_output_columns()`, which rejects
  profile columns that would reuse an output name, run before any prediction.
- `avg_comparison_setup()` accepts no variables (one copy) or several; for
  `state_time()` the stacked rows are numbered by `rowid`, with `rowidcf` for
  the profile when `variables` is given, and the `variables` columns hold the
  values used, as in `sops()`.
- Prediction reuses `avg_comparison_setup()`: the profiles are stacked once per
  value of the compared variable and predicted with one `sops()` call. `sops()`
  renumbers `rowid` over the stacked rows, and `counterfactual_array_from_tidy()`
  recovers each row's scenario and profile from its block position, giving a
  scenario x profile x time x state array.
- Real-time time totals interpolate the stacked individual SOPs, so each row
  starts from its own starting state, or from the state set in `variables` when
  it sets `p_var`. As in `avg_comparisons()`, `time_map` does not apply to
  `estimand = "sop"`.
- `individual_comparisons_from_array()` sums each state set
  (`state_set_occupancy()`), totals time per profile (`profile_time_totals()`),
  and applies `comparison_value()`. Rows are ordered by state set, comparison
  level, visit, then profile. Time benefit uses
  `time_benefit_profile_values()`, `comparison_scenario()`, and
  `trapezoid_row_totals()` in `R/sops-comparisons-reduce.R`. The averaged
  time benefit of `avg_comparisons()` is this per-profile result followed by
  `average_time_benefit()`, the mean over the profiles of each `by` group, for
  the point estimate (`profile_tidy_reducer()`) and for every draw
  (`profile_rows_from_stacked_sops()`).
- The output keeps each profile's observed covariates and starting state; in
  `comparisons()` the compared variable keeps its observed value (the contrast
  spans the scenarios), while in `state_time()` it holds the scenario's value.
  The profile's visit column is
  dropped because output times are prediction times. Bookkeeping columns that
  mostr adds to stored profiles (names starting with `.markov_`, such as
  `.markov_source_row`; `markov_internal_column()` in `R/markov-model-data.R`)
  are dropped too, as they are from every result: `sops_impl()` removes them
  from the prediction rows (`drop_markov_internal_columns()`), so they never
  reach estimates, recomputations in `inferences()`, or draws. Results match
  profiles to patients through the ID column and `rowid`; no code reads
  `.markov_source_row`.
- For `blrm`, every posterior draw is reduced to the same rows, and
  `summarize_posterior_draw_matrix()` summarizes them column by column, so
  estimates come from paired draws rather than from SOP summaries. Draws are
  returned only with `return_draws = TRUE`.
- Attributes use the same layout as average comparisons (`avg_args` with
  `by = NULL`, `comparison_args`, the stacked prediction data, and the setup
  fields), so inference can replay the calculation.

`markov_comparisons` and `markov_state_time` inherit from neither
`markov_sops` nor their averaged classes, because analytical and draw-based
inference dispatch on those classes. `inferences()` returns `blrm` results
unchanged and sends frequentist ones to `inferences_profile_results()`
(`R/sops-comparisons-individual-inference.R`):

- `method = "mvn"` draws coefficients with
  `generate_sop_coefficient_draws()`, as for individual `sops()`, and predicts
  the stacked profiles through the compiled execution plan
  (`comparison_coefficient_predictor()`, with the `soprob_markov()` fallback).
  `method = "fwb"` refits with `bootstrap_analysis_wrapper()` on the stored
  refit data and predicts the same stacked profiles. The ordinary resampling
  bootstrap is rejected, as for individual `sops()`. `sets_starting_state()`
  covers only averaged classes, so a set starting state keeps these methods:
  no patient average is formed.
- The comparisons are not averaged, but for stored profiles the FWB patient
  weights of each draw are kept (`fwb_baseline_weights()` per refit) and
  returned with the draws as `fwb_weight`, matched to rows by profile
  (`profile_index()`: `rowidcf` when present, else `rowid`), with the same
  `draw_weights_attached`, `draw_weight_col`, and
  `draw_weight_omission_reason` metadata as `sops()`. The weighted mean of a
  draw's rows equals the averaged function's draw. Supplied profiles cannot
  be matched to bootstrap patients, so they get no weights and the same
  warning as `sops()`.
- `profile_draw_reducer()` turns each draw's stacked array into the result
  rows immediately: visit-scale results reshape it
  (`stacked_to_counterfactual_array()`) for the class's reducer; real-time
  totals rebuild individual SOPs with only the previous-state column
  (`time_benefit_sops_from_array()`) and reuse
  `profile_results_from_individual_sops()`, so draws and point estimates
  share the interpolation and anchors. Only the draws x rows matrix is kept.
- `check_comparison_replay()` first reduces the fitted model's predictions and
  requires them to reproduce the stored estimates, because draws are matched
  to rows by position. `validate_comparison_draw_cells()` stops before drawing
  when draws x rows exceeds `mostr.max_sops_draw_cells`.
- Intervals come from `summarize_sop_draw_matrix()`, which summarises each
  cell's draws with the same function as `compute_ci_from_draws()`
  (`draw_summary_function()`); returned draws carry only
  the comparison key columns (plus any draw weight), and `get_draws()` joins
  the profile columns.
  Earlier inference columns and metadata are cleared first
  (`clear_comparison_inference()`).

Analytical inference (`inferences_delta_profile_results()` in
`R/sops-delta-comparisons-individual.R`) supports conditional variance only:
`delta_individual_subject()` makes `delta_resolve_vcov()` and
`delta_validate_target()` treat both classes like individual `markov_sops`,
and names the functions that make them in the error for unconditional
variance. Scope matches analytical averages: Wald intervals on first-order
full proportional-odds models, and for comparisons, differences with
`estimand = "sop"` or `"time_in_state"`.

- `delta_comparison_block()` runs the native derivative recursion
  (`run_sop_delta_plan()`, individual output) on one scenario's block of the
  stacked profiles at a time, so only two scenarios' derivative arrays are
  held at once. It sums states into each state set and, for time totals,
  applies `delta_comparison_time_weights()`: ones on the visit scale, or
  `delta_real_time_weights()` for real time, plus the baseline weight times
  each row's starting-state indicator, which has no coefficient derivative.
- A comparison row's derivative row is the comparison block's row minus the
  reference block's row for the same profile, time, and state set
  (`delta_comparison_row_index()`); a `state_time()` row's is its own
  scenario block's row (`delta_time_row_index()`). The same weights reproduce
  the stored estimates, which are checked before `delta_coefficient_state()`
  forms the standard errors. The coefficient representation is stored, so
  `vcov.markov_comparisons()` and `vcov.markov_state_time()` return
  covariance blocks through `delta_vcov()`.

`plot_comparisons()` (`R/viz-comparisons.R`) draws one estimate per time,
state set, and contrast, so `plot_comparisons_validate_data()` accepts
`comparisons()` rows only when their `rowid` column holds a single profile,
and otherwise errors with how to select, average, or plot the profiles
directly; the title then names one profile instead of an average. Displays
across profiles, such as distributions of the comparisons, are left to
ggplot2 on the data frame.

## Dependencies and execution

`VGAM` and `rms` fit frequentist transitions; optional `rmsb` fits Bayesian
models. `cpp11` registers native routines. `mvtnorm` supports coefficient draws;
`future`, `future.callr`, and `furrr` support parallel inference. `ggplot2`
produces plots. `data.table` handles repeated row binding, ordered joins,
grouped reductions, bootstrap row extraction, and baseline selection internally.
`rlang` raises errors (see "Errors" below).
`patchwork` composes figures in two website articles only, so it is listed in
`Config/Needs/website` rather than Suggests. Arrow,
sdprisk, survival, and ordinal are not required.

`sim_markov()` is the only exported generator. `preset` has no default: a
string selects a published model from the internal registry `markov_preset()`,
and `NULL` means the caller supplies `baseline_data`, `intercepts`, and
`lp_function`. Each registry entry provides a patient sampler, thresholds in
the engine's order (worst state first), a linear-predictor function, its
coefficients, the covariates passed to it, and the default treatment effect.
Any non-`NULL` model argument replaces that part of the preset and keeps the
rest, so a preset with changed thresholds or user-supplied patients needs no
new code. `n_patients` and `treatment_prob` only drive the preset's patient
sampler: combining them with `baseline_data`, or using them with
`preset = NULL`, is an error rather than being ignored. With a preset, the
random-number order is seed, patient sampling, treatment assignment, then
trajectories; the removed per-trial wrappers used the same order, so their
outputs are reproduced exactly.

The unexported engine `simulate_markov_trajectories()` runs the transitions,
one for each value of `times`, as one prediction step per requested time in
`sops()`; the state matrix is indexed by position in `times`, and the values
themselves go only to `lp_function` and the `time` column, so leaving out days
does not skip time. It passes `lp_function` the previous state, the time, the
requested covariates (always `tx` when present), `extra_params`, and
`treatment_effect` already multiplied by `exp(-treatment_effect_decay * (t - 1))`,
so decay works for user models as well as presets and the preset linear
predictors only multiply that value by `tx`. The worst state is absorbing by
default (`absorb = NULL`).

Before the first transition the engine checks its inputs. Starting states in
`baseline_data$yprev` are read by label (`as.character()` before the number),
never by factor code, so a factor whose levels are a subset of the states keeps
its state numbers, as `drop_absent_states()` keeps labels for bootstrap refits.
Each must be a whole number from 1 to `length(intercepts) + 1`; the engine
numbers states that way and cannot learn the order of other labels. Every
name in `covariate_names` must be a column of `baseline_data`, because a
missing one would reach `lp_function` as a missing argument or its default.
State probabilities are differences of neighbouring cumulative probabilities;
decreases smaller than `1e-12` pass the threshold-order check as rounding, and
the engine sets the resulting tiny negative probabilities to zero before
`cpp_sample_categorical_rows()`, which refuses any negative value.

The package linear predictors, `actt2_markov_lp()` (used by `"actt1"` and
`"actt2"`) and `violet_markov_lp()`, carry the internal attribute
`mostr_vectorized_lp`. The engine then calls them once per day with all active
patients' values, and `normalize_vectorized_markov_lp()` accepts one value per
patient or a matrix with one row per patient and one column per threshold. Any
other function, including every user-supplied `lp_function`, is called once
per active patient through `mapply()`, and `normalize_markov_lp()` validates
each result. Both paths give the same linear predictors, so the attribute
changes only speed, not the trajectories or the random-number stream; a test
compares the ACTT presets with a per-patient wrapper of `actt2_markov_lp()`.

The `"actt2"` preset uses coefficients from a fit with states 1 and 2 merged;
an added lowest threshold splits them again, with `yprev = 1` and `yprev = 2`
sharing the reference coefficient. `times = 1:60` extrapolates its
fitted time spline beyond 28 days; no alternate 60-day calibration is kept.
The `"actt1"` preset (`actt1_markov_parameters()`) is the ACTT-2 model with
two changes: starting states follow ACTT-1's reported counts (Beigel et al.,
2020), and the death threshold is -21.4071 instead of -22.0693, the value at
which the exact control-arm state probabilities (the product of the 28 daily
transition matrices) put 18% in the dead state on day 28. Tests check that
calibration with a test-only transition-matrix product. The earlier ACTT-1
model based on Rohde et al. (2024) has been removed.

The `"violet"` preset reproduces Frank Harrell's `simlongord` model: a 4-state
partial proportional-odds Markov fit to VIOLET whose time spline (knot at day
2) has threshold-specific slopes. `violet_markov_parameters()` stores his
printed coefficients with signs flipped, because mostr numbers states from
best (home) to worst (dead). The age coefficient is 0.0105 rather than the
printed (rounded) 0.011, because refitting the model to `simlongord` recovers
0.0105 and only that value reproduces its state proportions. Patients are
drawn jointly, which keeps the correlation of the three characteristics,
from `violet_baseline`: internal data in `R/sysdata.rda` (not exported), an
858-row table of distinct starting state, age, and SOFA combinations with
counts `n` summing to the 1,351 VIOLET patients. `data-raw/violet_baseline.R`
recovers these counts from `simlongord`, checks them against Harrell's
published summaries, and writes them with `usethis::use_data(internal =
TRUE)`. The ACTT presets have one baseline characteristic each and keep its
probabilities in code.

### Data-frame processing

Public results remain data frames with their existing SOP classes and metadata.
Internal table operations copy inputs with `as.data.table()` and convert results
back with `as.data.frame()`; no caller-owned object is changed by reference.
Binding, joining, and bootstrap extraction retain a base-R path for matrix and
list columns, so matrix-valued model predictors remain intact. The join helper
also uses that path for Cartesian joins and overlapping non-key column names.
Data-table query syntax is enabled only in the functions that use it, including
the bootstrap materializer serialized to parallel workers. Other functions keep
their existing data-frame subsetting semantics.

| Path | Implementation and contract |
|---|---|
| Draw chunks, bootstrap results, diagnostic panels, interpolation pieces | `utils.R`: `bind_rows_fill` uses `rbindlist(use.names = TRUE, fill = TRUE)` and resets row names. |
| Interpolation, time-in-state and empirical plot metadata | `utils.R`: `left_join_preserve_order` uses a typed data-table join, preserves left row/column order and repeated right matches, and permits many-to-many expansion. Missing keys match missing keys, not the literal string `"NA"`. |
| Treatment state-set sums, unweighted averages, time-in-state draw totals | `sops-comparisons-reduce.R`: `aggregate_value` groups observed rows without constructing formulas. It preserves aggregate's missing-value omission, factor levels, and ordering with the first grouping column varying fastest; `keep_na_groups = TRUE` keeps missing grouping values as their own groups. |
| Weighted averages | `sops-result-helpers.R`: `aggregate_sops_estimates` groups through data.table and retains `weighted_sop_mean`, including missing estimates and zero-total-weight groups. |
| Percentile and Wald intervals | `sops-draws.R`: `compute_ci_from_draws` groups through data.table and retains R's quantile and standard-deviation calculations and point-estimate centering. |
| Patient bootstrap materialization | `bootstrap_helpers.R`: the existing cached row plan still determines sampled copies and row order; data.table extracts the rows without constructing data-frame row names. |
| Repeated-ID prediction data | `markov-model-data.R`: sort a private row-index table by factor-coded ID and visit, then select the first row per ID. This preserves factor ID order, earliest visits, first-row ties, and missing visits ordered last. Bootstrap and FWB draws do not use it to choose starting rows; see `markov_bootstrap_starting_rows()` under the refit bootstrap. |

The package-wide review also covered simulation output, model-frame preparation,
backend prediction, analytical inference, diagnostics, reshaping utilities,
vignettes, and dataset creation. Matrix/array construction and native recursions
remain unchanged. Small metadata construction and joins, matrix-to-long reshaping,
the common-grid interpolation matrix path, and one-off vignette/data-generation
code retain their existing implementations. Diagnostic panels benefit from the
shared binder; their specialized aggregates retain their distinct missing-value
rules. No package-wide data-table conversion or thread-setting override is used.

Reproducible local timing scripts, original implementations, and measured results
are in ignored `benchmarks/local/`. Benchmarks include data-frame conversion and
output ordering, check old/new equivalence before timing, and distinguish helper
speedups from whole model fitting or inference performance.

### Errors

Every error the R code raises goes through `mostr_abort()` in
`R/mostr-abort.R`, a wrapper around `rlang::abort()`; `R/` has no `stop()`
calls, and a test in `tests/testthat/test-errors.R` fails if one appears. The
contract:

- Message parts are pasted without a separator, as `stop()` does, so a call
  converted from `stop()` keeps its wording. The text is used literally
  (`use_cli_format = FALSE`): braces and `%` are not interpolated and there are
  no cli bullets, so the package does not depend on cli.
- Every error has class `mostr_error`. `class` adds classes in front of it
  (`mostr_crossed_thresholds`, `mostr_delta_too_large`,
  `mostr_execution_plan_too_large`, `mostr_unsupported_link` and the
  `mostr_delta_*` classes of `sop_delta_condition()`), and `data` stores named
  fields in the condition, such as `required_bytes` or `draws`. Handlers that
  catch one kind of error test these classes, never the message.
- The call in "Error in `f()`:" is the exported function the user called,
  never an internal one. `mostr_error_call()` walks the call stack for frames
  running an exported function and takes the innermost one called from outside
  the package, so `inferences(sops(fit))` reports `sops()` when the error comes
  from `sops()`. When all such frames were called from package code (test files
  run inside the namespace), it takes the outermost one; with none, as in a
  parallel worker or a direct call of an internal function, no call is shown. A
  `call` argument threaded from every exported function was rejected: about 600
  call sites sit in internal functions several levels below the export, and
  each would need the argument.
- `mostr_abort(condition)` inside an error handler re-raises a caught condition
  unchanged, adding class `mostr_error` when it lacks it.

Errors raised in C++ with `cpp11::stop()` (36 in `src/sops.cpp`) are plain
`simpleError`s without a call. They check internal invariants (dimensions,
indices, probability mass) that the R code validates first, so users normally
meet the R error. Warnings still use `warning()`.

## Validation

### Mathematical notation in documentation

Vignettes and roxygen descriptions use the same symbols, defined locally so each
page can be read independently:

- `i = 1,...,n` indexes patients or independent clusters; `r = 1,...,m` indexes
  fitting rows. `p` counts all model coefficients. HC1 uses `(m-1)/(m-p)`;
  the finite-cluster correction uses `n/(n-1)`.
- `t = 1,...,d` indexes follow-up visits, with supplied starting states at 0
  (and -1 for second-order models). `K` counts all states, including absorbing
  states in `\mathcal{A}`. Older, previous, and current states are `h`, `k`, and `l`.
- `Y` denotes the outcome; `S` denotes occupancy probabilities, `T` transition
  probabilities, and `J` second-order joint probabilities. Bold symbols denote
  explicitly defined vectors or arrays; scalar entries retain `S_it(l)` and
  `J_it(k,l)`. Treatment scenarios use `z`.
- Coefficients are `beta`, fitted coefficients `beta-hat`, their estimated
  covariance `V_beta`, and prediction derivatives `G` (`G-bar` for an average).
  Use `\top` for transpose. Scores are column vectors: `psi_r` for a fitting
  row and `s_i` for their sum within a patient. The sandwich uses inverse total
  information `B`; unconditional inference uses `A^{-1} = n B`.
- `L` counts linear predictors (`K-1` for ordinal models) and `q` counts small
  design-matrix columns. `Gamma` is `L x q`; it is distinct from the coefficient
  covariance and from the sandwich score crossproduct `M`.

These conventions govern mathematical prose, not existing R argument names,
result fields, or local implementation variables.

### Package checks

`tests/testthat` retains model, recursion, inference, and diagnostic coverage.
Shared synthetic fixtures use explicit proportional-odds Markov transitions.
Every native routine in `src/sops.cpp` is checked against an independent
test-only R reference written from the mathematics of the calculation
(`tests/testthat/helper-sops-native-reference.R` and
`tests/testthat/helper-sops-delta-oracle.R`); these references are never
production fallbacks. They start from prediction designs that the package built,
so they cannot see a bug in how those designs are made.
`tests/testthat/test-sops-hmisc-equivalence.R` and the first test in
`tests/testthat/test-sops.R` compare first-order `soprob_markov()` results on
`vglm` fits with `Hmisc::soprobMarkovOrdm()`, which shares no `mostr` code.
Hmisc is only suggested, so these tests are skipped without it.

Intermittent missingness, `Ocens()`, and `start_states` are independently
checked against a plain-R brute-force `expand.grid()` path-summation oracle and
a plain-R iterative path-reweighting EM oracle in
`tests/testthat/helper-missing-states-oracle.R` (calling no package likelihood
code). `tests/testthat/test-path-likelihood-kernel.R` verifies C++ kernels
(`cpp_path_loglik`, `cpp_mostr_path_fit`, `cpp_mostr_nonpo_path_eval`,
`cpp_mostr_nonpo_path_fit`, `cpp_path_start_weights_batch`, and zero-expansion
`p0_weights` in `src/sops_fast.cpp`) including bit-exact `1T == 4T` OpenMP
parity; `tests/testthat/test-missing-states-oracle-grid.R` verifies end-to-end
`engine = "mostr"` fits, patient-clustered covariances, EM equivalence, and
`options(mostr.fast_path = TRUE)` vs `FALSE` downstream parity;
`tests/testthat/test-missing-states-mostr-refusals.R` checks all engine and
argument refusals; and `tests/testthat/test-bmostr-missing-states.R` verifies
`stanli::log_prob_grad()` against the brute-force `expand.grid()` oracle across
ten structural scenarios alongside live NUTS, SOP, and `posterior_predict()`
checks.

`tests/testthat/helper-slow-loop.R` closes that gap. It holds plain per-patient,
per-visit, per-previous-state loops for first- and second-order recursion, which
call no package code and take transition probabilities only from the fitting
package's `predict()`. `tests/testthat/test-sops-native-slow-loop.R` compares
public `sops()` and `avg_sops()` with those loops on a shared grid of model set-ups
from `tests/testthat/helper-grid.R` (engine, Markov order, time coding, odds
structure, absorbing states recorded by `mostm()` including an inner one, gaps,
an inline `log(time)` term, numeric previous states, and weights). It also compares analytical derivatives with numerical differences
(`tests/testthat/helper-numeric-jacobian.R`). Every finite-difference check
over model coefficients uses that file's one central-difference routine,
`central_difference_jacobian()`, which takes a function of the coefficients,
the coefficients and a relative step; `numeric_jacobian()` applies it to a
fitted model through `set_coef()`. The function being differentiated re-runs
the public calculation, so these checks share no derivative code with the
package.
`tests/testthat/test-sops-native-blrm-slow-loop.R` does the same draw by draw for
`blrm`, on hand-made posterior draws with a mocked design matrix. All hand-made
`blrm` fits in the tests come from `fake_blrm()` in
`tests/testthat/helper-mocks.R`, and the mocked design matrices from
`fake_blrm_design()` there.
`tests/testthat/test-slow-blrm.R` uses real `rmsb::blrm()` fits and runs only with
`MOSTR_RUN_SLOW=true`. Fixtures that many tests build with the same arguments,
such as the three-state `vglm` fit of `make_comparisons_case()`, are made once
per test run through `grid_fixture()` in `tests/testthat/helper-grid.R`, which
keeps them with the grid's fits.

Consistency checks run on the same grid, with patient-ID type (numeric,
character, factor) as a further axis. They need no known answer: each computes
one number by two public routes, checks a limit that holds for any model, or
checks that a change which should not matter leaves the result alone.
`tests/testthat/test-grid-consistency.R` covers probability limits, averages as
means of per-profile results, contrasts as differences of averages, state sets,
interpolation, analytical covariances, restarting the recursion part-way,
swapped comparison values, unused variables (zero contrasts whose analytical
standard errors are `NA`), later visits, and orm against vglm
on the same proportional-odds model. `tests/testthat/test-grid-consistency-time.R`
covers time in state, comparisons and time benefit, on the visit scale and in
real time, overall and within `by` groups. On CRAN only one set-up per engine
and Markov order runs. `tests/testthat/test-grid-data-changes.R` refits base
set-ups after changes to the data (row order, ID labels and types, treatment
coding, covariate units, an unused column with missing values, case weights
against duplicated patients) using the checks in
`tests/testthat/helper-grid-changes.R`; `tests/testthat/test-slow-grid-data-changes.R`
runs them on the remaining set-ups with `MOSTR_RUN_SLOW=true`.

Three tiers decide which tests run. On CRAN (`NOT_CRAN` unset or `false`) only
fast tests that pass for any seed run; every other test starts with
`skip_on_cran()`, and those whose pass depends on the seed say so in a comment.
With `NOT_CRAN=true` (`devtools::test()`, CI) every test runs except the
`test-slow-*.R` files, which also need `MOSTR_RUN_SLOW=true`. `AGENTS.md` gives
the rule for the CRAN tier and its time budget.

Inference is checked the same way, with few draws (MVN 20, refit bootstraps 3)
and the checks in `tests/testthat/helper-grid-inference.R`: non-negative
standard errors, ordered and nested limits, Wald centring and its agreement with
the null test, logit limits within [0, 1], percentile limits of an absorbing
state that never fall, zero variance for the sum over all states, standard
errors and contrast variances from the joint covariance or the draws, same seed
same draws with the caller's random state restored, swapped comparison values,
and bootstrap bookkeeping. `tests/testthat/test-grid-inference.R` crosses engine,
time coding and method in full on `avg_sops()` and checks that weighted
fractional-bootstrap profile draws reproduce the averaged draws;
`tests/testthat/test-grid-inference-array.R` covers result type, method,
engine, order, odds, weights, profiles, `by`, time scale and comparison type
pairwise in a 27-row covering array whose coverage a test re-checks; pairs the
package refuses are left to the refusal table. Every refusal is one row of the
table in `tests/testthat/test-refusals.R`, grouped into fitting, prediction,
inference, simulation (`sim_markov()`) and robust variance (`robcov_vglm()`):
a call, and the phrase or condition class its error must have; a `mostr_error`
must also show no call or an exported function. Other test files
check a refusal only where the table cannot: an error-text snapshot whose wording
is longer than the table's phrase, a warning or state after the error, or an
internal validator called directly.

Unconditional variance has an exact check that needs no draws.
`tests/testthat/test-sops-delta-unconditional-identity.R` rebuilds it from
three parts on the first-order orm and vglm grid fits, for `avg_sops()`, an
`avg_comparisons()` contrast and `avg_state_time()` in real time: the
conditional variance, the sample covariance of the patients' own predictions
divided by `n`, and twice their covariance with the coefficient influence
`n B s_i` carried through the Jacobian. The per-patient predictions come from
public `sops()` and `state_time()`, the scores and bread from
`compute_scores_orm()`, `compute_scores_vglm()`, `orm_model_bread()` and
`compute_observed_bread_vglm()`, and the Jacobian from the conditional result,
not from the code that adds the parts. At the maximum of the likelihood, with
the default `type = "HC0"` and `cadjust = TRUE`, the sum matches to rounding
(about 1e-12 relative), so the test asks for 1e-8; a part off by 1% fails it.
`tests/testthat/test-slow-mvn-delta.R` (`MOSTR_RUN_SLOW=true`) gives MVN and
conditional delta the same scaled covariance `1e-3 V`, so that the recursion
is linear over the draws, and asks MVN standard deviations from 20,000 draws to
match delta standard errors within 2%. Bootstrap against unconditional
variance and the coverage of the intervals are not tests: they are a one-off
validation study in the ignored `benchmarks/local/validation-unconditional/`,
whose scenarios and acceptance bands are in its README.

One function, `markov_msm_build()`, builds the prediction designs of every
visit for first- and second-order orm and vglm fits; `sops()`, MVN draws and
delta inference all use it through `compile_sop_execution_plan()`. It builds a
visit's design in one piece, or one combination of previous states at a time
above `mostr.max_batched_design_rows` rows, with identical results. Designs
built one previous state at a time (`markov_msm_build()` and
`markov_msm_run()`) are compared with
public `sops()` on every first-order grid set-up, plus spline, numeric
previous-state and factor-time set-ups, in `tests/testthat/test-orm-fast-path.R`.
Since `sops()` is checked against the readable loop, this check is indirectly
independent too.

The remaining test files are mostly table-driven: tests that differ only in
inputs share one `test_that()` with a list of cases, each named in the failure
message through `info`, and share their fits.

`soprob_markov_r_engine()` in `R/sops-engine.R` is not one of these test-only
references. It is the production engine written in R: the only one for `blrm`,
and the fallback when prediction designs exceed
`mostr.execution_plan_max_bytes`. It shares the visit and previous-state
helpers (`assign_sop_visit()`, `make_previous_state_column()`) with the
compiled path, so agreement between the two is not an independent check.

GitHub Actions runs R CMD check and runs the native and analytical-inference
tests under address/undefined sanitizers and Valgrind. Planted-bug checks, which
test whether the tests would fail on wrong code, are local tools in the ignored
`benchmarks/local/mutation/`. They plant bugs in the recursion, its derivatives,
the prediction designs, `blrm` prediction, simulation, robust covariance,
`mostm()` argument checks and plots; a test consolidation must not turn any
caught bug into a missed one.

The vignettes demonstrate Markov-generated data, including a custom
30-state generator and a waning-treatment-effect simulation study comparing
constant and time-varying treatment models on full-grid SOP and time-in-state
contrasts.

Numerical inference snapshots use a relative tolerance of 1e-7 to accommodate
platform-dependent rounding while preserving the stored regression baselines.
