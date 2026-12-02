# Decision record

What was decided in `mostr`, why, and which options were rejected and why.
Newest entries first. Each entry has a date, the decision, the reason, and
the options decided against. Where no reason was written down, the entry says
"reason not recorded" instead of guessing one.

This file is tracked by git and left out of the built package
(`.Rbuildignore`). Scripts and raw results may live in the gitignored folders
`design/`, `benchmarks/local/` and `scripts/`, but those stay on one machine, so
the conclusions and the numbers they rest on belong here. Commit hashes refer
to the branch where the work was done; issue and PR numbers refer to the
project's GitHub repository.

## 2026-12-02: Derived baseline cumulative-logit intercepts on public surfaces of `mostr_fit` (`s()` / `non_po`) and `bmostr_fit`

Exposed derived baseline cumulative-logit intercepts (`"Intercept"` for binary $K = 2$ outcomes; `"y>=<state>"` for $K \ge 3$ states, evaluated at zero `non_po` predictors) in canonical `[intercepts, location slopes, non_po shifts]` order across `coef()`, `vcov()`, `get_vcov_robust()`, `print()`, `summary()`, and `bootstrap_coefs()` for both `mostr_fit` (`is_nonpo = TRUE`) and `bmostr_fit`, matching pure proportional-odds `mostr_fit` and `orm` verbatim while keeping internal unconstrained log-spacings under the hood.

**Why and how the design was chosen.**
1. **Clean public vs. internal split on `mostr_fit` (`is_nonpo = TRUE`)**: `mostm_fit_mostr_nonpo()` and `mostm_fit_mostr_nonpo_paths()` keep the unconstrained `(alpha_mid, beta, log_gap_1..G, gamma)` parameters and their Wood-hybrid/unconditional covariance in `fit$theta_internal`, `fit$var_internal`, and `fit$orig.var_internal` (while `fit$nonpo_fit_info` stays internal), and populate public `fit$coefficients`, `fit$var`, `fit$orig.var`, `fit$effective.df.diagonal`, and `fit$u` via `mostr_nonpo_theta_to_public()` and exact Jacobian propagation $V_{\text{pub}} = J V_{\text{int}} J^T$ (`mostr_nonpo_vcov_to_public()`, matching central finite differences to $< 10^{-9}$ and exact pure-PO `mostr_fit` coefficients and standard errors in the zero-non-PO limit).
2. **Guaranteed non-crossing MVN sampling and round-trip `set_coef()`**: `generate_sop_coefficient_draws()` continues to sample MVN draws strictly on the internal unconstrained log-spacing scale so thresholds can never cross even under 100x inflated covariances; user-supplied public-scale `vcov` matrices (such as `stats::vcov(fit) * 100` or `get_vcov_robust(fit, type = "HC1")`) are mapped back via the exact inverse Jacobian $V_{\text{int}} = J^{-1} V_{\text{pub}} J^{-T}$ (`mostr_nonpo_vcov_to_internal()`, giving $< 10^{-11}$ parity between `vcov = NULL` and explicit `vcov = vcov(fit)`). `set_coef.mostr_fit()` accepts both public strictly decreasing threshold vectors (converting via $\delta_g = \log(\alpha_g - \alpha_{g+1})$ and refusing crossed thresholds via `mostr_abort()`) and internal vectors, and `bootstrap_coefs()` transforms batched C++ non-PO draws to public order and updates `bootstrap_coef_positions()` to public indices.
3. **Exact draw-by-draw posterior summaries on `bmostr_fit`**: `fit$draws_theta` remains untouched in internal unconstrained layout for compiled C++ SOPs (`cpp_run_sop_nonpo_batch()`), `cpp_path_start_weights_batch()`, and `posterior_predict()`. `bmostr_public_draws_theta()` (`R/bmostr-bayesplot.R`) reuses `bmostr_derived_thresholds()` to transform each posterior draw into `[y>=2..y>=K, slopes, non_po]` (or `["Intercept", slopes]` for $K = 2$), giving exact draw-by-draw posterior medians, means, credible intervals, and `stats::cov()` covariance in `coef()`, `vcov()`, `print()`, and `summary()` (verified to $< 10^{-14}$), while `as.array()` / `posterior::as_draws_*()` / `bayesplot` retain `Intercept[y>=...]`, `alpha_mid`, and `delta[1..G]` unchanged.

**Validation:** All affected `NOT_CRAN = "true"` suites pass with `0 FAIL / 0 ERR` (`test-mostr-splines-nonpo.R`: 123/123, `test-bmostr-bayesplot.R`: 290/290, `test-bmostr-engine.R`: 121/121, `test-bmostr-ppc.R`: 500/500, `test-bmostr-missing-states.R`: 131/131, `test-missing-states-oracle-grid.R`: 147/147, `test-missing-states-mostr-refusals.R`: 38/38, `test-mostr-engine.R`: 182/182), and full CRAN-mode `test_local(NOT_CRAN = "false")` passes with `2092 PASS / 0 FAIL / 0 ERR` (`97.11 s` in debug `load_all()` mode on Windows).

**Rejected options:**
- Exposing raw `alpha_mid` + `log_gap_1..G` publicly in `coef()` / `summary()`: inconsistent with pure-PO `mostr_fit`, `orm`, and `blrm` and forces users to manually exponentiate and cumsum spacings to read baseline cumulative log-odds.
- Sampling MVN draws directly on the public `(y>=2..y>=K)` scale: reintroduces threshold crossings under wide covariances, defeating the core non-crossing guarantee of the log-spacing parameterization.
- Using a delta-method approximation for `bmostr_fit` `vcov()` / `summary()`: unnecessary when exact draw-by-draw transformation of `draws_theta` is $O(D \cdot P)$ and exact.

## 2026-12-01: Intermittent missingness and unknown starting states for `engine = "mostr"` and `engine = "bmostr"`

Added exact intermittent-missingness marginalization (`missing_states = "average"`, `Ocens(lower, upper)`, sparse schedules including `n_obs == 0`) and unknown baseline starting states (`start_states`, `start_formula`) exclusively to the built-in frequentist `engine = "mostr"` and Bayesian `engine = "bmostr"` engines (`src/mostr_path_likelihood.h`, `src/paths.cpp`, `src/mostr_nonpo.cpp`, `src/sops_fast.cpp`, `R/missing-states-{plan,fit,start}.R`, `R/bmostr-{fit,priors,bayesplot,ppc}.R`).

**Why and how the design was chosen.**
1. **Strict engine scope (`mostr` and `bmostr` only; `orm`/`vglm`/`blrm` dropped & refused):** Rather than maintaining custom C++/Stan wrappers around `rms::orm()` and `rmsb::blrm()` (which require external compilation toolchains, `rms`/`rmsb` internals, and separate code paths), exact path-likelihood marginalization, `Ocens()`, `start_states`, and `start_formula` are supported strictly for `engine = "mostr"` and `engine = "bmostr"`. External engines (`"orm"`, `"vglm"`, `"blrm"`) refuse `"average"`, `Ocens()`, `start_states`, and `start_formula`, and require explicit `missing_states = "drop"` when plain `NA` states appear. Second-order models (`p2_var`) remain refused with unobserved states. Complete-data fast paths (`!use_paths`, empty `miss_u_idx`) are untouched with zero overhead (`0.0e+00` bit-identical outputs).
2. **Dropped `start_penalty` in favor of native auto-REML (`mostr`) and joint Bayesian `start_formula` (`bmostr`):** Removed the `start_penalty` argument completely. In `engine = "mostr"`, `start_formula = ~ 1` uses closed-form Dirichlet(0.5)-smoothed frequencies, while covariate and `s()` `start_formula` fits run through native `cpp_mostr_nonpo_fit()` with `s()` smooth blocks plus a single column-SD-standardized REML ridge block across parametric covariates (zero penalty on intercepts) — requiring zero `rms` and zero custom AICc/pentrace tuning. In `engine = "bmostr"`, `start_formula` is embedded jointly inside the same Stan model (sufficient-statistic multinomial for `~ 1`; centered Dirichlet `pi_start` + `beta_start` + `w_s_start` for covariates and `s()` smooths, exposed as `intercept_start`/`b_start`/`sds_start` in `default_priors()`), automatically propagating starting-state uncertainty into every posterior draw.
3. **Mega-vectorized A3 pure-Stan hybrid HMM (`bmostr`) and zero-expansion `t = 0` C++ SOPs:** For `engine = "bmostr"`, `bmostr_build_stan_path_model_spec()` generates a mega-vectorized pure-Stan hybrid HMM (Block 1 lossless `w_obs`-compressed observed transitions; Block 2 probability-space active-range forward recursion with zero `exp()`/`inv_logit()` inside the stretch loop) running via `stanli 0.30.0` with zero C++ compilation (`2.9 ms/eval` benchmarked on ACTT-2 scale; `max |Stan - expand.grid| <= 5.68e-14` across 10 structural scenarios including `Ocens`, `N_obs == 0`, nested RE, non-additive `yprev * tx`, `non_po = ~ yprev`, multi-absorb, and joint `start_formula`). Downstream SOPs/MVN/PPC avoid `|S|`-fold row expansion by passing optional `miss_u_idx`, `X_*_init_mix`, `p0_weights`, and `start_state_idx` directly into `cpp_run_sop_nonpo_batch()` and `cpp_run_sop_factorized_batch()` (`src/sops_fast.cpp`), with `cpp_path_start_weights_batch()` updating record-based weights $v_{ij}(\theta)$ in parallel OpenMP (`1T == 4T` bit-exact `0.0e+00`, `< 1e-12` parity vs `options(mostr.fast_path = FALSE)` pure-R reference across all 24 `mostr` checks and `bmostr_predict_sops_r()`). Native `src/mostr_path_likelihood.h`, `src/paths.cpp`, and `NonpoPathData` in `src/mostr_nonpo.cpp` compile with 0 `-Wall -pedantic` warnings and deterministic chunked OpenMP (`1T == 4T` `0.0e+00`).
4. **Plain-R brute-force `expand.grid()` + iterative EM oracle testing strategy:** Added `tests/testthat/helper-missing-states-oracle.R` implementing an independent plain-R brute-force `expand.grid()` path-summation oracle and a plain-R iterative path-reweighting EM oracle calling zero package likelihood code. Kernel tests (`test-path-likelihood-kernel.R`: 95/95 pass, `ll <= 7.11e-15`, `score <= 3.05e-09`, `hessian <= 4.60e-10`), `mostr` end-to-end oracle + EM tests (`test-missing-states-oracle-grid.R`: 143/143 pass, EM converges to C++ MLE `< 1e-6`, `logLik < 1e-8`), refusal tests (`test-missing-states-mostr-refusals.R`: 39/39 pass), and `bmostr` `log_prob_grad()` + live NUTS/SOP/PPC tests (`test-bmostr-missing-states.R`: 113/113 pass, `<= 5.68e-14` vs `expand.grid()`, 0.89 s in CRAN mode) all validate exact mathematical equivalence while keeping CRAN-mode additions under ~4 s total.

**Rejected options:**
- Porting legacy `rms::orm()` and `rmsb::blrm()` path wrappers (including rstan/cmdstan compilation and Stan cache management): adds heavy C++ toolchain complexity and duplicates maintenance across external engines now superseded by native `engine = "mostr"` and `stanli`-backed `engine = "bmostr"`.
- Keeping `start_penalty = TRUE/FALSE` with `rms::pentrace()` or a bespoke AICc grid search: forced either an `rms` dependency or manual tuning when native REML (`mostr`) and joint Bayesian priors (`bmostr`) regularize automatically.
- Expanding missing-start profiles into `|S|` copies across all `T` visits in C++ SOP propagation: multiplies downstream memory and transition work by `|S|` when only `t = 0 -> 1` depends on the mixture weights.

## 2026-11-30: Deferred multistate calibration plots (Pate et al. 2024 / `calibmsm`)

Deferred built-in multistate calibration plots and `calibmsm` integration recipes for future work rather than adding them alongside `posterior_predict()`.

**Context and considerations for future work.**
- `sops(fit)` already produces the individual-level predicted state occupancy probabilities $\hat{p}_{ik}(s, t)$ required for moderate multistate calibration assessment as formulated by Pate et al. (2024, *Statistics in Medicine*, `10.1002/sim.10094`) and implemented in `calibmsm` (BLR-IPCW, Aalen-Johansen pseudo-values, and MLR-IPCW).
- Because `mostr` focuses on discrete-time ordinal Markov transition models, future calibration helpers or `calibmsm` recipes should account for two domain-specific aspects: (1) discrete-time intermittent missingness and right-censoring (where IPCW or visit-level masking must distinguish non-absorbing censoring from carried-forward absorbing states), and (2) ordinal cumulative calibration curves $P(Y_{it} \ge k)$ alongside per-state occupancy probabilities $P(Y_{it} = k)$.

**Rejected options:**
- Bundling calibration plots or adding `calibmsm` to `Suggests` in this PR: out of scope for Bayesian posterior predictive checking and best designed separately once discrete-time IPCW and cumulative ordinal calibration requirements are settled.

## 2026-11-30: Forward-simulated `posterior_predict()` for `bmostr_fit`

Added the exported S3 generic `posterior_predict()` (`posterior_predict.bmostr_fit()` and `posterior_predict.default()` in `R/bmostr-ppc.R`) so users can run statistically valid Markov posterior predictive checks directly with `bayesplot::ppc_*()` while keeping `bayesplot`, `posterior`, and `stanli` strictly in `Suggests`.

**Why and how the design was chosen.**
1. **Full forward Markov simulation (`type = "trajectory"`, default) alongside `type = "one_step"`**: One-step conditional draws condition on observed `yprev` and cannot detect cumulative multi-step drift, absorbing-state miscalibration, or within-patient autocorrelation. `type = "trajectory"` rolls the Markov chain forward from each patient's starting profile across `times` (supporting 1st-order `p_var`, 2nd-order `p2_var`, `s()`, `non_po = ~ ...`, time-varying covariates, and all `bmostr` random-effect terms), carrying absorbing states forward with probability 1 once entered, using the exact non-crossing cumulative logit latent-logistic identity $Y = 1 + \sum_{m=1}^{M} \mathbb{I}(L < \eta_m)$, $L \sim \text{Logistic}(0, 1)$, vectorized in BLAS over draws and patients.
2. **Absorbing-state carry-forward and missing-visit masking (`newdata = NULL`)**: Because `prepare_markov_data()` drops rows after an absorbing state, `bmostr_ppc_build_observed_grid()` reconstructs the known observed trajectory on `times`: directly observed visits in stored `fit_data` keep their observed states, absorbing states entered at $t_a$ are carried forward to every later $t > t_a$ in `times`, and genuinely unobserved non-absorbing visits (intermittent missingness or right-censoring after a non-absorbing state) are masked out so `attr(yrep, "y")` contains zero `NA`s and aligns 1-to-1 with `yrep`. Supplied `newdata` cleanly supports both longitudinal panels (Case B: 1-to-1 row alignment with optional `attr(yrep, "y")`) and baseline-only counterfactual profiles (Case C: `S x (N * T)` in patient-major `(patient, time)` order with `attr(yrep, "y") = NULL`).
3. **Group-persistent random effects (`re_mode = "marginal"` default vs `"fitted"`)**: Under `re_mode = "marginal"`, one fresh group-level random effect $b_{r,g}^{(s,\text{rep})} \sim \mathcal{N}(0, \sigma_r^{(s)2})$ is drawn per unique group key $g$ (including nested `center:id` via `bmostr_re_group_keys()`, with unique synthetic keys for absent/`NA` grouping columns) per draw $s$ and held constant across all visits $t = 1, \dots, T$. Holding $b_{r,g}^{(s,\text{rep})}$ constant across time preserves realistic within-patient persistence and guarantees Law-of-Large-Numbers convergence of empirical trajectory state proportions to analytical `avg_sops(..., re_mode = "marginal")` (and `"fitted"` to `avg_sops(..., re_mode = "fitted")`).
4. **Plain integer matrix contract for `bayesplot`**: Returns a plain `S x N_col` integer matrix (`1..K`) carrying `y`, `ylevels`, `newdata`, `type`, `re_mode`, `draw_indices`, `chain`, and `iteration` attributes, accepted directly by `bayesplot::ppc_bars()`, `ppc_bars_grouped()`, `ppc_stat()`, and `ppc_stat_grouped()`. On ACTT-2 (`N = 200, T = 14, S = 200`, `s(time) + non_po = ~ tx`, `absorb = "8"`, R 4.6.2, AMD Ryzen AI 9 HX 370), full forward trajectory simulation ran in `0.78 s` (debug `load_all()` build; `< 1 s` target).

**Rejected options:**
- Defaulting to `type = "one_step"` (like standard regression `posterior_predict()`): conditions on observed `yprev` at every visit and masks cumulative multi-step Markov misspecification.
- Drawing independent random effects at each visit $t$ under `re_mode = "marginal"`: destroys within-patient correlation and disagrees with the trajectory-level Gauss-Hermite marginalization used in `avg_sops(..., re_mode = "marginal")`.
- Leaving post-absorbing visits absent when `newdata = NULL`: would omit dead patients from later-day PPC summaries when `fit_data` came from `prepare_markov_data()`.

## 2026-11-30: `bayesplot` and `posterior` compatibility for `bmostr_fit` and draw-bearing `mostr` outputs

Added first-class `bayesplot` and `posterior` S3 compatibility (`R/bmostr-bayesplot.R`) for both `bmostr_fit` models and all six draw-bearing downstream result classes (`markov_avg_sops`, `markov_avg_state_time`, `markov_avg_comparisons`, `markov_sops`, `markov_state_time`, `markov_comparisons`), while keeping both `posterior` and `bayesplot` strictly in `Suggests` (`DESCRIPTION`) via R >= 3.6 delayed S3 registration (`@exportS3Method`).

**Why and how the design was chosen.**
1. **Bit-exact 3D chain layout & derived baseline thresholds**: `bmostr_extract_stanli_matrix()` flattens `[iteration, chain, variable]` in R's column-major order so `array(mat, c(iter_sampling, chains, n_vars))` reproduces raw `stanli::as_draws_array()` draws bit-for-bit (`max_abs_diff == 0`). `bmostr_extract_draws_array()` exposes derived baseline thresholds (`Intercept[y>=<label>]` from `alpha_mid` + `exp(delta)`), `alpha_mid`, fixed/spline slopes, `delta[1..G]`, `non_po` coefficients, bracketed hyperparameters (`sds[...]`, `sd_non_po[...]`, `sd[...]`), and random effects (`r_<group>[<level>]` / `r_<group>:<coef>[<level>]`) with guaranteed unique names.
2. **Per-iteration NUTS diagnostics & log-posterior**: `bmostr_compute_diagnostics()` retains cleaned per-chain post-warmup matrices from `stanli::get_sampler_params(inc_warmup = FALSE)` as `diagnostics$sampler_params` and post-warmup `lp__` as `diagnostics$lp`. `bayesplot::nuts_params.bmostr_fit()` returns `data.frame(Chain = integer, Iteration = integer, Parameter = factor, Value = double)` matching `bayesplot:::nuts_params.list()` (`Chain` as `integer`, because `bayesplot 1.16.0` `mcmc_nuts_acceptance()` and `mcmc_nuts_stepsize()` error when `Chain` is a `factor`), and `bayesplot::log_posterior.bmostr_fit()` provides the matching 3-column `lp` table so all `mcmc_nuts_*()` plots and `mcmc_pairs(..., np = ..., lp = ...)` work cleanly.
3. **Chain-preserving subsampling & downstream propagation**: For `bmostr_fit`, `select_posterior_draws()` selects balanced per-chain draws (`floor(n / C)` iterations per chain; deterministic evenly spaced when `seed = NULL`, sorted per-chain random sample when `seed` is set) and attaches `bmostr_chain_map`. `.chain` and `.iteration` flow through `sops()`, `avg_sops()`, `state_time()`, `avg_state_time()`, `comparisons()`, `avg_comparisons()` (including `time_benefit` and `time_map` interpolation), and `get_draws()`, so `posterior::summarise_draws(res)` reports finite `rhat` and `ess_bulk` on marginalized outputs while leaving `blrm` and frequentist draw schemas untouched. Frequentist and `blrm` draw objects emit 1-chain arrays so `bayesplot::mcmc_areas()` / `mcmc_intervals()` work uniformly across all engines.

**Rejected options:**
- Moving `posterior` or `bayesplot` into `Imports`: adds unnecessary heavy runtime dependencies (including `ggplot2`/`dplyr`/`reshape2` stacks from `bayesplot`) when delayed `@exportS3Method` works cleanly with zero hard imports.
- Returning `Chain` as a `factor` in `nuts_params.bmostr_fit()`: verified against live `bayesplot 1.16.0` that `mcmc_nuts_acceptance()` and `mcmc_nuts_stepsize()` fail with a vctrs/dplyr type-combination error unless `Chain` is `integer`.
- Including `posterior_predict()` in this change: explicitly deferred to a separate PR to keep scope focused.

## 2026-11-29: Lightweight Bayesian engine `engine = "bmostr"` (`stanli`-only, v1)

Stacked on `feat/mostr-splines-nonpo` (`4a106e9`), `mostm()` now offers `engine = "bmostr"` (`class = "bmostr_fit"`, `R/bmostr-priors.R`, `R/bmostr-fit.R`), a lightweight Bayesian cumulative logit engine powered by `stanli` (`Suggests`, `Additional_repositories: https://seantalts.r-universe.dev`) with zero `rms`/`mgcv` dependency and zero Stan C++ compilation overhead.

**Why and how the design was chosen.**
1. **Unified Track 1 parameterization + compiled C++ posterior SOPs**: `bmostr_parse_re()` strips lme4-style random effects (`(1 | g)`, nested `(1 | g1 / g2)` -> `(1 | g1) + (1 | g1:g2)`, `(1 + x || g)` -> `(1 | g) + (0 + x | g)`, `(0 + x | g)`) and passes the fixed-effects + `s()` formula and `non_po = ~ ...` directly to `mostr_build_nonpo_design()`. Posterior draws are stored in exact `mostr_nonpo` layout (`draws_theta`), feeding directly into compiled OpenMP `cpp_run_sop_nonpo_batch()` via `bmostr_predict_sops_draws()` with `< 1e-12` parity against the pure-R reference `bmostr_predict_sops_r()` (`options(mostr.fast_path = FALSE)`). Correlated random slopes `(1 + x | g)` are refused in v1 in favor of uncorrelated `||` syntax, and a small-$J$ ($J \le 3$) random-slope guardrail warns users toward direct interaction coding with a shrinkage prior.
2. **Centered Dirichlet baseline simplex + single-$\tau$ Kronecker non-PO priors**: The default `intercept` prior places `pi_base ~ dirichlet(rep_vector(conc, K))` with `conc = 1 / (0.8 + 0.35 * max(K - 3, 0))` at centered covariates `x_center`, deterministically yielding `alpha_mid` and cancellation-free `delta_g = log(log1p(pi_{g+1}/S_{g+1}) + log1p(pi_{g+1}/cum_low_g))` with zero manual Jacobian and zero separate `delta` priors. Lagged previous-state coefficients (`b_yprev`) default to `student_t(3, 0, 10)` so daily persistence is never over-shrunk; other slopes (`b`) default to `normal(0, 5)`; `sds` defaults to `exponential(1)` (main) / `exponential(2)` (interaction); `sd_non_po` defaults to `exponential(2)` with precomputed Cholesky factors `W = tau * (L_time * Z * L_state')` (zero inversions inside HMC); `sd` defaults to `exponential(1)` (intercepts) / `exponential(2)` (slopes). `default_priors()` lists every overridable parameter name, `prior = list(...)` validates every class/name and refuses `"flat"` on scale/threshold parameters, and `sample_prior = "only"` enables exact prior predictive checks through `avg_sops()` / `avg_comparisons()`.
3. **Exact RE handling (never silently setting $b_i = 0$)**: For stored cohorts (`newdata = NULL`) and observed group levels, `re_mode = "fitted"` (the default) uses each profile's fitted posterior RE draws. For unseen group levels in `newdata`, missing grouping columns, or explicit `re_mode = "marginal"` / `include_re = FALSE`, unseen or nuisance REs are integrated out via 9-point Golub-Welsch Gauss-Hermite quadrature over $\mathcal{N}(0, \sum \sigma_r^2 x_r^2)$ while keeping conditioned `by` subgroup REs (such as `diagnosis` in `by = "diagnosis"`) at their fitted posterior draws.
4. **Lossless sufficient-statistics row compression and safe threading**: Identical `(y, X_loc, Z_npo, RE)` rows are compressed into multiplicity weights `w_row` whenever `n_comp <= 0.75 * n`, and `Z_npo` is deduplicated into `U_npo` unique rows for `exp()`/`log1m_exp()`. `parallel_chains` defaults to `mostr_resolve_threads(use_option = TRUE)` (`1L` by default) so parallel `future` simulations never oversubscribe CPU cores.

**Rejected options:**
- Requiring `cmdstanr` or `brms`: heavy C++ compilation toolchain and slow compile times on every formula change.
- Correlated random slopes `(1 + x | g)` with LKJ Cholesky matrices in v1: adds funnel geometry and divergence risk for small-to-moderate subgroup counts; deferred beyond v1.
- Silently setting unseen or marginalized random effects to `b_i = 0`: produces biased conditional-at-zero probabilities rather than marginal SOPs.

## 2026-11-29: Penalized splines `s()`, guaranteed non-crossing log-spacing `non_po = ~ ...`, and dropping analytical `method = "delta"` for `engine = "mostr"`

Stacked on `feat/mostr-engine` (`61e09c8`), `engine = "mostr"` now supports self-tuning penalized cubic splines `s(x, k, sp)` directly inside `formula` (including smooth interactions such as `tx * s(time)`) and guaranteed non-crossing partial proportional odds via `non_po = ~ ...` (`R/mostr-splines-nonpo.R`, `src/mostr_nonpo.cpp`, `src/sops_fast.cpp`), while analytical `method = "delta"` is cleanly refused for `engine = "mostr"` (staying intact for `engine = "orm"` and `engine = "vglm"`).

**Why and how the design was chosen.**
1. **No exported `s()` function**: `s(...)` is parsed directly from the formula AST (`mostr_rewrite_s_calls()` / `mostr_parse_s_call()`) and replaced by internal matrix placeholders before calling `stats::model.frame()` / `stats::model.matrix()`. Thus `mostr` never masks `mgcv::s()` or `brms::s()`. In main `formula`, `s(x)` defaults to `k = min(10, n_unique)` orthogonalized into one unpenalized linear column plus `k - 2` unit-variance curved modes with exact integrated squared second-derivative identity penalty `I`; interactions such as `tx * s(time)` keep main `tx` and linear `time` unpenalized while shrinking the entire interaction deviation (both linear and curved) toward `0`.
2. **Guaranteed non-crossing log-spacing `non_po = ~ ...` with Option A syntax**: With $K$ states ($M = K - 1$ thresholds, $G = K - 2$ adjacent spacings), the middle anchor $\eta_{i, k_{\text{mid}}} = \alpha_{\text{mid}} + x_{i,\text{loc}}^\top \beta$ and positive spacings $\Delta_{i,g} = \exp(\delta_g + \sum_t z_{t,i}^\top W_t b_{t,g}) > 0$ make threshold crossing and negative probabilities mathematically impossible everywhere (including extreme extrapolation and MVN draws). Bare terms default to `k_state = min(G, 10)` ($B_t = I_G$ when $G \le 10$ to recover both smooth trends and exact 1–2 threshold steps; smooth cubic B-spline or smoothest eigenfunctions when $k_{\text{state}} < G$, or `B_t = 1_G` for 1-df tilt `k = 1`). Continuous `s(time)` in `non_po` defaults to a 2D `(time x state)` tensor grid `k = c(min(n_unique - 1, 5), min(G, 5))` with separate smoothing parameters for time curvature and state variation, shrinking all the way to `0` = pure PO.
3. **Quasi-REML, Wood (2016) unconditional covariance, and fixed-basis bootstrap/FWB**: Outer Laplace-REML (`cpp_mostr_nonpo_fit()`) applies patient-clustered dispersion protection $\hat{\phi} = \max(1, \text{tr}(V_{\text{bayes}} J_{\text{cluster}}) / \text{edf})$ so frailty/clustering cannot cause under-smoothing while exact Markov fits ($\hat{\phi} \approx 1$) are unaffected. `vcov(fit)` uses the PSD hybrid Wood-sandwich $V_{\text{bayes}}(\text{adj}\cdot J_{\text{cluster}} + P)V_{\text{bayes}} + V_{\text{uncond,add}}$ (reducing to exact cluster-robust sandwich when unpenalized and Wood Bayesian + smoothing-parameter uncertainty when penalized). Pure PO calls without `s()` or `non_po` bypass the non-PO solver completely and stay on `mostm_fit_mostr()` with zero overhead. Bootstrap and FWB refits hold the fitted spline/state basis and full-sample REML `sp` fixed by default (`options(mostr.bootstrap_refit_sp = TRUE)` re-selects `sp` per draw), preserving coefficient/eigenvector alignment across resamples and exact `options(mostr.fast_path = TRUE)` vs `FALSE` parity.
4. **Drop analytical `method = "delta"` for `engine = "mostr"`**: User decision — `engine = "mostr"` is aimed at fast `method = "mvn"`, `"bootstrap"`, and `"fwb"` inference (including penalized splines and non-PO models where linear-threshold delta differentiation does not apply). `R/sops-delta-core.R`, `R/sops-delta-inference.R`, and `R/sops-delta-unconditional.R` refuse `mostr_fit` cleanly with class `mostr_delta_unsupported_engine`, while `"orm"` and `"vglm"` delta support remains 100% intact.

**Rejected options:**
- Exporting an `s()` helper function from `mostr`: would mask `mgcv::s()` and `brms::s()` whenever users attach `mostr` alongside them.
- Unconstrained linear-threshold partial proportional odds (`VGAM`-style): allows threshold crossing and negative state probabilities under extrapolation or MVN simulation draws.
- Recomputing spline eigendecompositions inside every bootstrap resample: causes arbitrary eigenvector sign flips and misaligned columns in `bootstrap_model_coefs()`.
- Maintaining analytical `method = "delta"` on `engine = "mostr"` for pure PO only while refusing it for `s()` / `non_po`: rejected by the user in favor of a single, consistent rule for `engine = "mostr"`.

## 2026-11-27: Standalone zero-`rms` `"mostr"` engine (default), pure `"orm"` separation, C++ `splines::ns()` support, and unified fast MVN/bootstrap stack

Stacked cleanly on top of `perf/fast-sops-inference` (`870a6b0`), `mostr` now ships its own zero-`rms` proportional-odds cumulative logit engine (`engine = "mostr"`, S3 class `"mostr_fit"`), makes `"mostr"` the default engine of `mostm()`, restores `engine = "orm"` to pure `rms::orm()` with no hybrid interception, moves `rms` from `Imports` to `Suggests` (adding base-recommended `splines` to `Imports`), wires `"mostr_fit"` into both the factorized C++ MVN engine (`R/sops-mvn-fast.R`, including matrix-level `avg_state_time()` and linear `avg_comparisons()` draw reduction) and the batched C++ OpenMP bootstrap/FWB engine (`src/mostr_boot_batch.cpp`, `R/mostr-bootstrap-fast.R`, `R/sops-bootstrap-batch.R`) with exact C++ `splines::ns(x, df)` (`basis_type = 1L`) and `rms::rcs()` (`basis_type = 0L`) knot/basis recomputation, and routes every optimization through the global `options(mostr.fast_path = FALSE)` opt-out (`mostr_use_fast_path()`).

**Why and how the design was chosen.**
1. **Clean engine separation (`R/mostr-fit.R`, `R/mostm.R`, `DESCRIPTION`):** intercepting `engine = "orm"` with a hybrid fast path blurred `engine = "orm"`'s contract and still required `rms`/`Hmisc` for `Design` metadata, preventing `mostr` from dropping `rms` as a hard dependency or natively supporting `splines::ns()`, `splines::bs()`, `stats::poly()`, and inline `factor()`. Building `"mostr"` on pure base R `stats::model.frame()` / `stats::model.matrix()` / `stats::terms()` (preserving `predvars`, `xlevels`, `contrasts`, `assign`), native `mostr_recode_y()`, native `robcov_mostr()`, and exported S3 methods (`coef`, `vcov`, `logLik`, `nobs`, `terms`, `formula`, `model.frame`, `model.matrix`, `predict`, `print`, `summary`, `set_coef`) delivers zero-`rms` default workflows, exact `~1e-14` MLE and robust sandwich covariance parity with `rms::orm()`, and a completely unintercepted pure `rms::orm()` reference via `engine = "orm"`.
2. **Compiled C++ Schur-Newton solver & batched bootstrap/FWB (`src/mostr_solver.cpp`, `src/mostr_pipeline.cpp`, `src/mostr_boot_batch.cpp`):** exact cancellation-free log-space cumulative-logit evaluation, tridiagonal `LDL^T` + LAPACK `dpotrf`/`dpotrs` Schur complement with Takahashi inverse `I^{-1}`, sufficient-statistics row compression (`cpp_mostr_compress_rows()`), fused C++ cluster scores (`cpp_mostr_scores()`), one-step patient-score jump + one-hot sparsity + Montgomery middle-row logistic kernel in `cpp_mostr_bootstrap_batch()`, and exact in-place `splines::ns(x, df)` (Type-7 weighted quantiles + Cox-de Boor cubic B-splines + Householder QR projection, matching `splines::ns()` to `~3e-15`, `0/50` fallbacks, `1T == 4T` `0.00e+00`, `< 1e-9` SE/CI parity vs full R refits) and `rms::rcs()` knot recomputation. (Renamed from the prototype `src/orm_*.cpp` / `cpp_orm_*` names so the compiled engine filenames and entrypoints match `engine = "mostr"`.)
3. **Unified fast MVN & global opt-out (`R/sops-mvn-fast.R`, `R/mostr-options.R`):** `"mostr_fit"` plugs directly into `beta_draws_to_factorized_coefs()`, `mvn_model_supports_fast_path()`, and `cpp_run_sop_factorized_batch()` for `method = "mvn"`, inheriting Branch 1's 48x–1,500x MVN and matrix-level draw-reduction speedups alongside batched C++ bootstrap/FWB, all gated cleanly by `options(mostr.fast_path = FALSE)` and strictly single-threaded by default (`workers = NULL | 1`, `mostr.threads = 1L`).

**Rejected options:**
- Keeping the fast C++ solver hidden inside `engine = "orm"`: forced `rms` to remain in `Imports`, kept `rms::Design` overhead and `splines::ns()` refusals on the default path, and prevented `engine = "orm"` from serving as a pure `rms::orm()` reference.
- Falling back to R refits whenever `splines::ns(x, df)` shifts knots in bootstrap resamples: would have lost the batched C++ bootstrap speedup on the recommended zero-`rms` formula syntax.

## 2026-11-27: Matrix-level MVN draw reduction for `avg_state_time()` and linear `avg_comparisons()`

Eliminated intermediate `[D * G * T * K]` R `data.frame` materialization in `inferences(..., method = "mvn")` for `avg_state_time()` and `avg_comparisons(estimand = "sop" | "time_in_state")` (`R/sops-mvn-fast.R`, `R/sops-avg-time.R`, `R/sops-comparisons-inference.R`, `R/sops-inference.R`).

- **Compact matrix path**: `inferences_simulation_fast(..., return_matrix_only = TRUE)` returns the `[D x (G * T * K)]` matrix from `cpp_run_sop_factorized_batch()` directly without constructing a long `avg_sops` draw table. `inferences_mvn_avg_state_time_fast()` and `inferences_mvn_avg_comparisons_linear_fast()` apply state-set summation, optional real-time trapezoidal integration weights (`time_map`, `baseline_time`, `target_times`, including set starting states `p_var %in% names(variables)` and observed `by` groups), and pairwise contrasts (`difference` or `ratio`) directly in matrix form (`draw_mat %*% W_op`), summarize in C++ via `summarize_sop_draw_matrix_fast()` (preserving `0 / 0` undefined-draw warnings), and attach compact reduced `draws` only when `return_draws = TRUE`.
- **Fallback & RNG parity**: Both paths gate on `mostr_use_fast_path()` and snapshot/restore `.Random.seed` if C++ reports crossed thresholds or an error, so the reference path replays identical draws and diagnostics. `sop_draw_matrix_to_df()` also builds repeated metadata column-wise instead of via `[.data.frame`, avoiding multi-million-element character rowname allocation.
- **Measured speedups (installed `-O2` build, R 4.6.2, AMD Ryzen AI 9 HX 370, ACTT-2 `n = 1,000`, `T = 28`, `K = 8`, `return_draws = TRUE`)**:
  - `no_cont_cov` (`y ~ yprev + rcs(time, 4) + tx`, `D = 5,000`): `avg_state_time` 0.20 s (1T) / 0.10 s (12T), `avg_comparisons(sop)` 0.25 s (1T) / 0.14 s (12T), `avg_comparisons(time_in_state)` 0.27 s (1T) / 0.12 s (12T), `avg_comparisons(time_benefit)` 0.18 s (1T) / 0.06 s (12T), `avg_sops` 0.62 s (1T) / 0.47 s (12T) [0.09 s with `return_draws = FALSE`] — down from 9–24 s before matrix-level reduction (`~100x–200x` speedup).
  - `linear_age` (`y ~ yprev + rcs(time, 4) + tx + age`, `U = 1,000` unique profiles, `D = 5,000`): `avg_state_time` 19.76 s (1T) -> 2.72 s (12T, 7.26x), `avg_comparisons(sop)` 19.70 s (1T) -> 2.79 s (12T, 7.06x), `avg_comparisons(time_in_state)` 19.71 s (1T) -> 2.79 s (12T, 7.06x), `avg_comparisons(time_benefit)` 20.45 s (1T) -> 2.79 s (12T, 7.33x).
  - Parity: `max_diff <= 1.24e-14` vs `options(mostr.fast_path = FALSE)` (`D = 50`); `1T` vs `12T` bit-exact `0.0e+00` across all estimands and draw counts.

Rejected: optimizing the R `data.frame` reduction (`aggregate_value()` / `merge()`) while still materializing the `[D * G * T * K]` `avg_sops` draw table, which keeps `O(D * G * T * K)` memory allocation and R-level grouping overhead proportional to `D`.

## 2026-11-27: Factorized C++ SOP & MVN engine for `orm` and `vglm`, strict 1T default, and `options(mostr.fast_path = FALSE)` opt-out

Added a compiled factorized first-order SOP and draw-reduction engine (`src/sops_fast.cpp`, `R/sops-factorized.R`, `R/sops-mvn-fast.R`, `R/mostr-options.R`) that accelerates `sops()`, `avg_sops()`, `state_time()`, `avg_state_time()`, `comparisons()`, `avg_comparisons()`, and `inferences()` (`method = "mvn"`, `"bootstrap"`, `"fwb"`) for both `engine = "orm"` and `engine = "vglm"` (including partial proportional odds) without altering `mostm()`, `DESCRIPTION`, or `rms`/`VGAM` fitting.

- **Factorized design & bit-exact profile deduplication**: First-order transition design matrices are decomposed into patient-invariant `(T - 1) * O` blocks, origin-invariant static blocks, and bilinear interactions instead of materializing stacked `[N * O * (T - 1)]` model matrices in R. Identical baseline profiles are collapsed with O(N) IEEE-754 bit-exact hashing (`cpp_dedup_profiles()`), counterfactual arms share `exp(-b_i)` when additive, and grouped averages / `time_benefit` / draw summaries (`cpp_summarize_draw_matrix()`) aggregate directly in C++.
- **Unified MVN batching**: `inferences(..., method = "mvn")` draws `beta_draws` first (guaranteeing identical RNG streams across paths), maps coefficients once (`t(beta_draws)` for `orm`, `get_effective_coef_map() %*% t(beta_draws)` for `vglm`), and evaluates all `D` draws in one `cpp_run_sop_factorized_batch()` call. Any draw with crossed thresholds or errors falls back to the reference loop so exact diagnostics and error classes are preserved.
- **Strict single-threaded default (`mostr.threads = 1L`)**: Single-call operations and `inferences(..., workers = NULL | 1)` run strictly single-threaded so outer `future` simulation loops never oversubscribe CPU cores. `mostr_resolve_threads()` clamps thread counts by `OMP_NUM_THREADS` and `OMP_THREAD_LIMIT`, and R worker paths (`apply_to_bootstrap()`, `apply_to_fwb_bootstrap()`, `apply_sop_simulation_draws()`) force `options(mostr.threads = 1L)` inside each worker.
- **Global opt-out (`options(mostr.fast_path = FALSE)`)**: Every new fast path checks `mostr_use_fast_path()` and falls back cleanly to the reference implementation when set to `FALSE`, letting users and reviewers verify numerical parity directly.
- **Measured speedups (installed `-O2` build, R 4.6.2, AMD Ryzen AI 9 HX 370, ACTT-2 `n = 400`, `T = 28`)**:
  - `engine = "orm"` (`y ~ yprev + rcs(time, 4) + tx`): `avg_sops` 270 -> 20 ms (13.5x), `avg_state_time` 310 -> 20 ms (15.5x), `avg_comparisons(time_in_state)` 290 -> 20 ms (14.5x), `avg_comparisons(time_benefit)` 410 -> 10 ms (41.0x), `inferences(avg_sops, method = "mvn", n_draws = 1000)` 72,310 -> 80 ms 1T (903.9x) / 50 ms 12T (1,446.2x), `inferences(time_benefit, method = "mvn", n_draws = 1000)` 50 ms 1T / 50 ms 12T (762.0x on D=50 parity), `inferences(avg_sops, method = "bootstrap", n_draws = 20, workers = 1)` 10,530 -> 5,050 ms (2.1x); all `max_diff <= 7.66e-15`, `1T vs 12T = 0.0e+00`.
  - `engine = "orm"` with continuous covariate `age` (`U = 400` unique profiles): `avg_sops` 250 -> 10 ms (25.0x), `avg_comparisons(time_benefit)` 440 -> 10 ms (44.0x), `mvn avg_sops (D = 1000)` 76,720 -> 1,600 ms 1T (48.0x) / 360 ms 12T (213.1x), `mvn time_benefit (D = 1000)` 1,630 ms 1T / 250 ms 12T (176.8x on D=50 parity); all `max_diff <= 8.88e-15`, `1T vs 12T = 0.0e+00`.
  - `engine = "vglm"` (`y ~ yprev + rcs(time, 4) + tx`): `avg_sops` 250 -> 20 ms (12.5x), `avg_state_time` 290 -> 20 ms (14.5x), `avg_comparisons(time_in_state)` 290 -> 30 ms (9.7x), `avg_comparisons(time_benefit)` 380 -> 20 ms (19.0x), `mvn avg_sops (D = 1000)` 69,110 -> 80 ms 1T (863.9x) / 50 ms 12T (1,382.2x), `mvn time_benefit (D = 1000)` 50 ms 1T / 30 ms 12T (1,505.0x on D=50 parity), `bootstrap avg_sops (B = 20, 1T)` 52,360 -> 43,280 ms (1.2x); all `max_diff <= 1.07e-14`, `1T vs 12T = 0.0e+00`.
  - CRAN-mode tests (`NOT_CRAN=false`): 71.94 s (budget `<= 90 s`); `devtools::check(vignettes = FALSE, args = "--as-cran")` (`-Wall -pedantic`, `--run-donttest`, full `NOT_CRAN=true` tests): `0 errors | 0 warnings | 0 notes`.

Rejected: coupling the factorized SOP/MVN speedup to a new model-fitting backend (`mostr_fit`) or changing `DESCRIPTION` dependencies in the same PR. Splitting the engine-agnostic prediction and inference speedup into its own branch (`perf/fast-sops-inference`) keeps review scope small and benefits both `orm` and `vglm` immediately.

## 2026-11-17: `sim_markov()` reads starting states by label and refuses missing covariates

`sim_markov()` reads `baseline_data$yprev` by its labels, so a factor with
levels 4 to 7 starts patients in states 4 to 7 (#41). Before, the factor's
codes were used: with levels 4 to 7, all 200 day-1 ACTT-2 patients of a
one-day `prepare_markov_data()` set started three states too low.
Starting states that are missing, fractional, outside 1 to K, or labels that
are not state numbers are refused. Every name in `covariate_names` must be a
column of `baseline_data`; a missing one is an error, where before only "none
present" gave a warning. Both choices were the user's.

Rejected: refusing factor `yprev` altogether. Factors are what
`prepare_markov_data()` returns, and reading by label is how the package
treats states elsewhere (`drop_absent_states()` never renumbers). Rejected:
matching non-numeric labels such as `"ward"` to states by level order;
`sim_markov()` numbers states 1 to K and has no other source for their order.
Rejected: a warning per missing covariate. The help page already said the
columns are required, and an `lp_function` with a default argument would run
on that default for every patient.

## 2026-11-17: vglm fits use VGAM's per-term assignment unless constraints name spline columns

`mostm(engine = "vglm")` gives `VGAM::vglm.fit()` VGAM's usual one assignment
per term, unless `constraints` names single columns of an inline `rms` basis
such as `"rms::rcs(time, 4)time'"`; only then does the fit use one assignment
per basis column. Reason: VGAM's `cm.VGAM()` matches `parallel` formulas and
`constraints` names against the assignment names, and with one name per
column `parallel = FALSE ~ rms::rcs(time, 4)` silently fitted a proportional
odds spline (#42). With the VIOLET preset (400 patients, seed 1),
`parallel = FALSE ~ rms::lsp(day, 7)` gave 10 coefficients and log-likelihood
-1785.041 through `mostm()`, against 14 and -1781.755 through `VGAM::vglm()`.
The returned fit keeps the per-column assignment, as before, so prediction
and `VGAM::constraints(type = "term")` are unchanged.

A `constraints` list naming spline columns together with a `parallel` formula
naming that spline is refused (user's choice). Rejected: translating the
formula so the term name covers all its columns. It would work, but relies on
how VGAM evaluates the family's constraint expression, and everything the
combination can say is also expressible in `constraints` with
`parallel = FALSE`. Rejected: always fitting with the per-term assignment,
which would remove the existing per-column constraints feature.

## 2026-11-17: Infinite covariate values in `newdata` left as they are

With an infinite covariate value in `newdata` (for example `tx = Inf`),
`sops()` returns the limiting state probabilities. `inferences(method =
"delta")` stops with the base-R error "missing value where TRUE/FALSE needed",
because the analytical kernel in `src/sops.cpp` passes on `0 * Inf = NaN`
derivatives without reporting a failure. This was found while checking an
outside review report (#48). The behaviour stays: no result is wrong, only the
error is unclear. Reason for not changing it: not recorded beyond the
maintainer's choice.

Rejected, for now: refusing non-finite covariate values in `newdata`, as
missing values are refused; and having the delta kernel report non-finite
derivatives with a clear error.

## 2026-11-17: Real-time results show starting states that never occur as outcomes

A starting state that occurs only as `yprev` at the first visit, such as an
admission-only screening state, is not a fitted state (#50). Real-time
results that start at `baseline_time` now give it its own row. That row holds
its share of starting states at `baseline_time` and probability 0 at every
mapped visit. This applies to `interpolate_sops()`, `time_in_state()`,
`state_time()`, `avg_state_time()` and `avg_comparisons(estimand =
"time_in_state")`, and `state_sets` may name the state. Visit-scale `sops()`
and `avg_sops()` are unchanged. The user chose this. With it, probabilities
sum to one at every time, totals cover the whole period, and the delta
operators, whose baseline term already used the observed starting states,
rebuild the stored estimates. Before the fix, in a 300-patient example where
25% of patients started in such a state, normalisation inflated the
probabilities at day 0 by 1 / 0.75. `avg_state_time()` then gave state 5
10.41 days instead of 10.19, and its delta inference failed.

Rejected:
- Leaving the state out and not rescaling before the first visit. Totals
  would add up to less than the follow-up, with nothing in the output to
  explain the gap.
- Adding the state to visit-scale `sops()` and `avg_sops()` as well. That
  touches the prediction backends and the bootstrap's handling of absent
  states for rows that are always 0.
- Refusing such data in `mostm()`. A screening state is a legitimate design.

## 2026-11-17: An explicit `cluster` must group the fitting rows by patient

**Decided (#53).** In analytical inference, an explicit `cluster` (a vector
or a formula) must split the fitting rows into the same groups as the stored
`id_var` column: one cluster per patient, and all of a patient's rows in one
cluster. The labels may differ under conditional variance. Under
unconditional variance they must still be the starting-profile patients.
Anything else is refused.

**Why.** Without a check, an ID vector from data reordered after the fit
summed the scores of different patients. In a 150-patient `actt2`
simulation (1486 fitting rows), this changed delta standard errors by up to
16% (orm) and 17% (vglm) under conditional variance, and by up to 12% and
15% under unconditional variance, with no message. One cluster per row and
clusters of whole sites were accepted under conditional variance, and the
result said `cluster_level = "patient"`. The help page already said that
clusters other than patients are not supported.

**Rejected:** accepting coarser clusters, such as sites holding whole
patients, under conditional variance and recording their level. The
maintainer chose the patient grouping only.

**Also decided.** `get_vcov_robust()` on a `mostm(engine = "vglm")` fit now
recomputes when `cluster`, `bread`, `type` or `cadjust` is given, as for orm.
Without `cluster`, such a correction treats the fitting rows as independent,
for both engines. A user who leaves out `cluster` may want exactly that.
Rejected: clustering on the stored patient column by default when only a
correction is given.

**Not changed (decided 2026-11-13).** `inferences(method = "mvn" |
"bootstrap" | "fwb")` ignores `cluster` and a matrix `vcov` without saying so.
These methods cluster on the stored patient column, so their numbers are
right. Reason not recorded.

## 2026-11-17: Penalized orm sandwich subtracts each patient's share of the penalty gradient

For a penalized `orm` fit, `robcov_orm()` now subtracts `P beta / G` from
each patient's score sum (`P beta / n` from each row when there is no
cluster) before forming the meat (#49). The log-likelihood scores of a
penalized fit sum to the penalty gradient `P beta`, not zero, so the
uncentred meat had an extra `(P beta)(P beta)' / G`. The bread, the inverse
of the penalized information, was already right. The maintainer chose this
form from the options below.

Measured on simulated ACTT-2 data (250 patients, 28 days,
`y ~ yprev + rcs(time, 3) + tx`; R 4.6.2, rms 8.2-1; scripts in
`benchmarks/local/orm-penalty-sandwich/`):

- Old SE / corrected SE, largest over coefficients: 1.04 (penalty 1), 1.58
  (10), 1.97 (100), 2.40 (1,000), 4.54 (10,000). Conditional delta SEs of
  `avg_sops()` moved by at most 1.19, median about 1.00; day-28 treatment
  differences by at most 1.004.
- Monte Carlo, 200 data sets, mean SE / SD of the estimates; the band set
  before the run was +-10%. Old meat 0.93 to 1.46 (penalty 10) and 0.90 to
  1.81 (penalty 100). Corrected 0.90 to 1.07 and 0.89 to 1.10. Its low end
  is shared by coefficients the penalty barely moves (`tx` 0.95), which is
  the usual small-sample shortfall of a sandwich.

Options rejected:

- Centring the patient score sums: gives the same numbers at convergence
  (within 1e-10), but it would also remove gradient left by an incompletely
  converged unpenalized fit, which the sandwich does not do today. The
  explicit penalty term keeps unpenalized fits bit-identical and states the
  estimating equation.
- A share of `P beta` in proportion to each patient's number of rows: SEs
  1 to 5% lower and slightly less well calibrated (0.87 to 1.06 at penalty
  100).
- Keeping the old meat because `rms::robcov()` does the same: it overstates
  coefficient SEs by multiples at large penalties.

Unconditional variance still refuses penalized `orm` fits; whether the
corrected scores allow lifting that refusal was not checked.

## 2026-11-17: `inferences()` refuses interpolated SOPs

`inferences()` stops on a result of `interpolate_sops()`, for all four
methods, and names the supported order,
`interpolate_sops(inferences(x), time_map = )` (#58). Before, it accepted
them because they keep the `markov_avg_sops` or `markov_sops` class, but
inference replays the visit SOPs and matches them to the rows by `time`,
which is then on the real-time scale. On `actt2` with 200 patients and
visits 1 to 6 mapped to days 3 to 28, the bootstrap and FWB of `avg_sops()`
left 48 of 56 rows without an interval, and 4 (bootstrap) and 5 (FWB) of the
other 8 did not contain the estimate (day 3, state 1: estimate 0.0012,
interval 0.038 to 0.080). FWB of `sops()` for 3 profiles left 144 of 168
rows without an interval, and none of the other 24 contained the estimate.
MVN and delta stopped with messages about misaligned cells. The user chose
refusing when asked.

Rejected: supporting the reverse order by replaying the visit SOPs, running
inference on them and interpolating again with the stored `time_map`,
`baseline_time` and target times. It would be a second route to results the
documented order already gives, it would need `normalize` stored on the
result, and it would need its own tests; delta would still interpolate only
the interval endpoints, as it does in the documented order.

## 2026-11-17: Null tests agree with their interval; none for percentile intervals

`inferences(null = )` tests on the scale of the interval it reports (#57).
Percentile intervals (the default of `mvn`, `bootstrap` and `fwb`) carry no
`statistic`, `p.value` or `s.value`. Logit intervals of delta SOPs are tested
on the logit scale, and Wald intervals keep the Wald test. Ratio draws follow
R arithmetic: `x / 0` is `Inf` and stays in the percentile limits, and `0 / 0`
is left out with a warning.

Reason: the old Wald test on the estimate's scale disagreed with the interval
next to it. In `actt2` simulations (n = 200, six fits, 1000 MVN draws, times
1 to 28, both orders of `tx`), the 5% test disagreed with the 95% percentile
interval in 50 of 2688 ratio tests. Flipping `c(0, 1)` to `c(1, 0)` changed
the decision in 32 of 1344 rows, while the percentile interval never changed.
For differences it disagreed in 22 of 672 rows. For delta SOPs (n = 400, 20
profiles, 4480 rows) with `null = 0.05`, it disagreed with the logit interval
in 87 rows; a logit-scale test disagreed in none. The maintainer chose to
follow marginaleffects 1.0.0, which reports no p-value for
`inferences(method = "simulation")` and keeps its test and interval on one
scale. Users who want a p-value with draws use `conf_type = "wald"`. The
draws from `get_draws()` allow any other summary.

Rejected:
- A p-value found by inverting the percentile interval,
  `2 * min(share of draws <= null, share >= null)`. It agreed with the
  interval (4 disagreements in 2688 tests, all at its edge) and does not
  depend on the order of a ratio. But it moves in steps of 1/`n_draws`, it is
  0 when every draw is on one side, and it has no test statistic. It would
  also differ from marginaleffects.
- A Wald test of `log(ratio)`. It does not depend on the order, but it still
  disagreed with the percentile interval in 30 of 2688 tests, and it does
  nothing for differences.
- Keeping the test and documenting the disagreement. Users would still see a
  p-value of 0.054 next to an interval that excludes 1.

For zero denominators, dropping the `x / 0` draws silently removed exactly
the draws that make the upper limit infinite. With 5% such draws in
constructed data, `conf.high` was 8.2 instead of `Inf`. In a real ordinary
bootstrap (n = 50, 300 resamples), 15 resamples had no death and so gave a
death ratio of `0 / 0`; these are still dropped, but now with a warning.
Rejected: returning `NA` limits whenever any draw is undefined, which would
remove the interval for every rare state in a small bootstrap.

## 2026-11-17: CRAN-mode test budget raised from 60 to 90 seconds

The tests may take at most 90 seconds in CRAN mode on the development machine
(AGENTS.md, "Tests on CRAN"). On 2026-11-16 they took 69 seconds on R 4.6.2
with no other R processes running (561 tests, 275 skipped on CRAN), above the
old limit of 60 seconds; the earlier figure of about 50 seconds was measured
on R 4.6.1, and the cause of the rise (R 4.6.2 or tests added since) was not
measured. The 60-second limit was the
project's own margin, not a CRAN rule; why 60 was chosen was not recorded.
CRAN asks for about 10 minutes for the whole check. A full
`R CMD check --as-cran` of the built tarball took 7.2 minutes here, of which
about 3 minutes without the `\donttest{}` examples (install 36 s, examples
47 s, tests 85 s, vignette 12 s), which leaves room even on machines two to
three times slower.

Rejected: skipping more tests on CRAN to get back under 60 seconds. It would
take checks away from CRAN for a margin CRAN does not require.
On 2026-11-18 the bug fixes #39 to #59 had added 74 tests that run on CRAN
(22 s), and the tests took 94 seconds. Nine of the new tests, each slow and
repeating a check that a faster CRAN test of the same fix makes (or, for the
bootstrap test of #47, left to CI), now skip on CRAN: 88 and 91 seconds in
two runs. The skips saved about 11 s in their own files, but runs vary by a
second or two per file and fits the skipped tests made are now paid by the
next test. About 24 of the 90 seconds are spent outside the tests (helpers,
fixtures built at file level, testthat itself). win-builder ran the tests in
45 to 47 seconds on R-release and R-devel before these skips.

## 2026-11-17: blrm random intercepts are matched by cluster value, never by Stan's index

**Decided** (issue #39). `get_blrm_gamma_draws()` names every column of the
random-intercept draws once by the cluster value it belongs to:
`rmsb::blrm()` numbers clusters as `as.integer(as.factor(cluster))` and Stan
names the draws `gamma[1]`, ..., `gamma[Nc]`, so `gamma[k]` becomes
`levels(as.factor(model$clusterInfo$cluster))[k]`, using the number in the
brackets. `blrm_random_effect_matrix()` then matches prediction rows to
columns by name only. A row is never matched against Stan's index or a
`gamma[...]` name with the brackets removed, and draws whose numbers are not
exactly 1 to the largest cluster number of the fit are an error.

For `cluster()` on a variable other than the patient, such as
`cluster(site)`, the random intercept of a prediction row is looked up by
that variable, which rmsb records as `clusterInfo$name`, not by `id_var`.
`id_var` is used only when the fit does not record the name. The package
owner chose this.

**Why.** The old code removed the brackets from `gamma[k]` and matched
patient IDs against `k` whenever every ID in `newdata` was among those
numbers, so patients got the draws of other patients without any message. On
real rmsb 1.1-2 fits, 29 of 30 patients with character IDs `"1"` to `"30"`
got wrong intercepts, and per-patient `sops(include_re = TRUE)` probabilities
differed by up to 0.735. Naming the draws once, where they are read, leaves
one place that knows Stan's numbering; the per-call cache
(`cache_blrm_gamma_draws()`) and the test stand-ins (`model$gamma_draws`) go
through the same function. For `cluster()` on a non-patient variable, the
owner's reason for choosing the look-up by `clusterInfo$name` was not
recorded.

**Rejected.** Refusing fits with `cluster()` on a non-patient variable in
`mostm()`, and refusing only `include_re = TRUE` for such fits. Reason not
recorded.

## 2026-11-17: Posterior medians of totals and interpolations come from the draws

**Decided.** For `blrm` results with `posterior_summary = "median"`,
`time_in_state()` takes `total_time` from the median of the draw-level
totals, and `interpolate_sops()` takes `estimate` from the median of the
interpolated draws, without renormalizing medians (#40). This is what
`state_time()`, `avg_state_time()` and the comparison functions already did.
`plot_time(scale = "proportion")` divides by the length of follow-up (the
number of visits, or the real-time span with `time_map`) instead of by the sum
of the plotted estimates.

**Why.** The median of a sum is not the sum of the medians, and medians of
probabilities need not sum to one. In a real `blrm` fit (60 patients, 10
visits, 1,000 draws) `time_in_state()` differed from `avg_state_time()` by up
to 0.024 visits, the eight state totals added to 9.900 instead of 10, and
`interpolate_sops(normalize = TRUE)` with an identity time map moved an
observed-visit probability from 0.5079 to 0.5220. A constructed 3-visit case
gave a total of 0 with interval [1, 1]. For the proportion plot, the user chose
the follow-up length because the share of follow-up in a state is then the
posterior median of that share in each draw.

**Rejected.** Keeping the sum of the plotted estimates as the denominator for
`plot_time(scale = "proportion")`: every bar would span exactly 0 to 1, but
the shares would be rescaled medians, not medians of shares. Posterior means,
`orm` and `vglm` results give the same proportions either way.

## 2026-11-17: `blrm` `cppo` scores follow the fit; `ppo` without `cppo` is refused in `mostm()` (#46)

**Decided.** The scores that scale the partial proportional-odds effects of a
`blrm` fit are computed as `cppo(ylevels)[-1]`: one call on all state levels,
keeping the elements for the cut-points "y >= state 2" to "y >= state k".
`mostm(engine = "blrm")` refuses `ppo` without `cppo` before sampling, and
checks the `ppo` formula for `factor()` and for `ns()`, `bs()` and `poly()`
terms as it checks the main formula.

**Why.** `rmsb::blrm()` sets `pposcore <- cppo(ylev)` and its Stan model
(`lrmconppo.stan`) uses `pposcore[j]` for the cut-point at level j. On a
40-patient, 10-state fit with `cppo = rank` (rmsb 1.1.2), the probabilities
from the posterior draws reproduced Stan's stored `log_lik` to 4.6e-14 with
`cppo(ylevels)[-1]`. They missed it by up to 2.7 with mostr's earlier
one-state-at-a-time `vapply()`, and by 0.35 with `cppo(ylevels[-1])`, the
scores of `rmsb::predict.blrm()`. For a `cppo` that works value by value, all
three agree (9e-14). mostr can't predict from an unconstrained fit. Refusing
before sampling saves the user a full MCMC run that ends in an error at
`sops()`, which is what the `?mostm` example did.

**Rejected.** Matching `rmsb::predict.blrm()` (`cppo(ylevels[-1])`), because
for `cppo` functions that use other states' values it departs from the model
that was sampled. Refusing such `cppo` functions outright, because the fit's
scores are well defined. Fitting unconstrained `ppo` with a warning, because
none of mostr's SOP functions could use the result.

## 2026-11-16: `violet_baseline` becomes internal data

**Decided.** The table of starting state, age and SOFA score combinations of
the 1,351 VIOLET patients (858 rows with counts `n`) moved from the exported,
documented dataset `data/violet_baseline.rda` to internal data in
`R/sysdata.rda`, written by `data-raw/violet_baseline.R` with
`usethis::use_data(internal = TRUE)`. Its help page is gone; its provenance
(how the counts are recovered from Harrell's `simlongord`, and the references)
is now a comment at the top of `data-raw/violet_baseline.R`. `LazyData` was
dropped from DESCRIPTION because `data/` is now empty.
`sim_markov("violet", n_patients = 500, times = 1:28, seed = 1)` returns an
`identical()` result before and after the move (`rlang::hash()`
`5f822a4d0af8d6d4ec83a6d7af9c0941`).

**Why.** The maintainer sees no reason for users to access the table
directly; `sim_markov("violet")` is how they use it. Keeping it out of the
exported API also leaves less to document and maintain for the first CRAN
release.

**Rejected.** Dropping the table and sampling starting state, age and SOFA
score independently from stored marginal probabilities, as the ACTT presets
do for their single baseline characteristic. Independent sampling would lose
the correlation between the three characteristics (for example, patients who
start on a ventilator have higher SOFA scores) and so change the simulated
outcomes.

## 2026-11-16: Help-page examples run, each with its own short set-up

**Decided** (issue #26). Every exported function's help page has examples
that `R CMD check` runs. Each example repeats a short set-up:
`sim_markov("actt2", n_patients = 200, times = 1:14, seed = 1)`,
`prepare_markov_data(absorb = 8)` and `mostm()` with the default orm engine
and optimizer (entry of 2026-11-08), then calls the function. Sizes and
draws:

- **orm examples: 200 patients over 14 days.** With 100 patients over 10 days
  state 3 occurs about 7 times, and 0.3% to 1.5% of multivariate normal draws
  of the coefficients (3 seeds, 4000 draws each, model-based covariance) give
  crossed cut-points, so `inferences(method = "mvn")` stops with an error for
  some draws; at 200 patients over 14 days, none of 4000 draws crossed for any
  of 3 seeds. The draws come from an eigen decomposition, whose eigenvector
  signs can differ between BLAS libraries, so a seed does not make a fragile
  data set safe on every platform.
- **vglm examples: 100 patients over 10 days.** The vglm engine's robust
  covariance dominates their time: 4.9 s to fit 200 patients over 14 days
  with a factor previous state, against 1.8 s at 100 over 10. Over 5 seeds,
  100 or 150 patients over 7 days gave VGAM warnings or a covariance that is
  not positive definite for 1 or 2 seeds; 100 over 10 gave none. The four
  `robcov_vglm` method examples moved from 40 patients over 6 days, which
  printed VGAM warnings about intersecting predictors, to this size, and the
  `?mostm` example from 200 patients over 14 days (6.6 s) to 100 over 10.
- **20 coefficient draws, 10 refits.** The SOP recursion is repeated for
  every draw (about 0.05 s for 200 patients and two arms), so `n_draws = 20`
  for `method = "mvn"`, 10 refits in `bootstrap_model_coefs()`, and 10 in
  the `\donttest{}` refit bootstraps. The comments say to use 1000 or more.
- **`avg_comparisons()` shows no draws.** It is the first example that
  fits a model in `R CMD check`'s alphabetical order, so it also pays about
  2.5 s for loading rms and Hmisc.
- **The `blrm` fit stays in `\donttest{}`.** Every `blrm` fit tried took 35 to
  90 s of Stan sampling here. The previous example (ACTT-2, 60 patients over
  14 days, `ppo = ~time`) took 72 s with 149 divergent transitions;
  proportional-odds ACTT-2 fits warned about low effective sample sizes.
  60 VIOLET patients over 10 days with `ppo = ~time` and `loo = FALSE` gave no
  warnings in about 45 s; the VIOLET preset simulates a partial
  proportional-odds time effect.

**Timings** (AMD Ryzen AI 9 HX 370, R 4.6.1, rms 8.2.1, VGAM 1.1-14, installed
build, all examples in one session as in `R CMD check`). Without
`\donttest{}`: the slowest are `avg_comparisons` 4.1 s (including loading
rms), `vcov.robcov_vglm` 2.7 s, `plot_sops` 2.5 s, `coef.robcov_vglm` 2.4 s,
`plot_comparisons` and `mostm` 2.3 s; `R CMD check --as-cran` with
`_R_CHECK_EXAMPLE_TIMING_THRESHOLD_=5` reported no example over 5 s, and all
examples took 53 s. With `\donttest{}`: `mostm` 49 s, `inferences` 4.3 s,
`avg_comparisons` 4.2 s, `avg_sops` 4.0 s; all examples took 105 s.
`--as-cran` runs `\donttest{}` examples too.

**Rejected.** A fitted orm or vglm object stored in `data/`: these objects
change with rms and VGAM versions, and `mostm()` stores its data and settings
on the fit, so a stored fit could break with any new version of either
package. An internal helper that returns an example fit: the examples would
no longer show how to fit a model, and they could not be copied and run
outside the package. `\dontrun{}` for the `blrm` fit: it can run, it is only
slow, which is what `\donttest{}` is for.

## 2026-11-16: Robust and unconditional variance do not depend on covariate units

**Decided.** The vglm observed information (`compute_observed_bread_vglm()`)
differentiates the scores with a step of
`eps^(1/3) * max(|beta_j|, 1 / max|X_vlm[, j]|)` instead of
`eps^(1/3) * max(1, |beta_j|)`, and measures the asymmetry of the score
Jacobian as `max |J_ij - J_ji| / sqrt(|J_ii J_jj|)` instead of against
`max(1, max|J|)`. The bread of unconditional variance
(`delta_validate_named_matrix(positive_definite = TRUE)`) uses the shared
correlation-scale rule, `markov_correlation_positive_definite()`, so orm,
vglm and unconditional variance accept and refuse the same matrices (entry of
2026-11-13 below).

**Why.** With `age` multiplied by 1e6 in the test grid's vglm fit, its
coefficient is about 1e-8 and the old step of 6e-6 moved the linear
predictors by up to 500, so `mostm()` refused the information. With the same
change, the raw rule of `delta_validate_named_matrix()` refused the orm and
vglm breads: their smallest raw eigenvalue came out as -1e-18 times the
largest, below what `eigen()` resolves, while the correlation-scale ratio is
0.0028. After the change, the robust covariance of the grid vglm fit with
`age` times 1e6, 1e-6, 1e9 or 1e-9, transformed back, matches the unscaled fit
within 4e-10; unconditional standard errors match it within 3e-14 (orm) and
7e-11 (vglm). On five vglm grid fits (linear, spline and factor time,
second-order partial proportional odds, weighted) the robust covariance moved
by at most 2e-10 relative, and delta standard errors by at most 1.3e-10.
Unconditional standard errors of ordinary fits are `identical()` before and
after the bread rule changed, because it only accepts or refuses. The
Jacobian asymmetry on the grid fits is now 2e-11 to 5e-11, against the
unchanged cut-off of 1e-5.

**Rejected.** A step from each coefficient's standard error: the scores depend
on the coefficients only through the linear predictors, and
`1 / max|X_vlm[, j]|` is the change in a coefficient that moves a linear
predictor by at most 1, so it needs no further matrix inversion. It is 1 for
intercepts and 0/1 columns, whose steps are unchanged. Moving the
positive-semidefinite check of supplied and robust covariances to the
correlation scale: a semidefinite matrix may have a zero variance, which
`cov2cor()` cannot scale, and the raw rule can only be lenient under
rescaling, not refuse; a negative variance it lets through is refused per
estimate by `delta_jacobian_variance()`.

## 2026-11-16: `variables` cannot set the time or gap column

**Decided.** The six SOP, time and comparison functions refuse the model's
time column and its `gap_var` column in `variables` (issue #29), as a named
list or as bare names (`stop_visit_columns_in_variables()`).

**Why.** The recursion sets both columns at every visit from `times`
(`assign_sop_visit()`), so a value given in `variables` had no effect: a
comparison of two times was exactly 0 with standard error 0, and `avg_sops()`
returned a garbled `time` column. Visits are chosen with `times`, and real
time with `time_map`. The `time_covariates` columns of the issue no longer
exist (removed 2026-11-13).

**Plots (added 2026-11-16, after the renaming of issue #12).**
`plot_lp_difference()` and `plot_transitions()` had the same problem without
using the shared resolvers, and now call `stop_visit_columns_in_variables()`
too, with wording for plots. `plot_transitions(comparison = "difference")`
plotted a difference of 0; `plot_lp_difference()` stopped with the unclear
error "replacement has 1 row, data has 0". `plot_lp_difference()` also refuses
the previous-state column (`p_var`): its grid sets that column to each
panel's state after applying `variables`, so the value was lost in the same
way; the panels are chosen with `previous_states`. `plot_transitions()` keeps
accepting `p_var` in `variables`, because there it sets the starting state,
as in `sops()`.

## 2026-11-16: Exported argument names settled before the first CRAN release

**Decided** (#12). The renames are `absorbing_state` / `absorbing_states` to
`absorb` (`prepare_markov_data()`, `sim_markov()`); `follow_up_time` to
`times` (`sim_markov()`); `x` and `profile` to `model` and `newdata`
(`plot_lp_difference()`); `fit` to `model` (`robcov_vglm()`); `n_boot` to
`n_draws` (`bootstrap_model_coefs()`); `target_states` to `state_sets`
(`time_in_state()`); and `type` to `geom` (`plot_time()`). They come with no
deprecation aliases, because nothing has been released. `compare_se_orm_vglm()`
is no longer exported.

**Why.** After the first CRAN release, each rename would need a deprecation
cycle. Every new name is already used for the same concept elsewhere in the
package.

- `prepare_markov_data(absorb)` has **no default**. The old default, `6`
  (death in VIOLET), silently removed rows from data in which 6 is not death.
  `absorb = NULL` is the explicit way to keep every row. A `NULL` default was
  rejected: forgetting `absorb` would then keep the rows after death, and
  `mostm()` would fit dead-to-dead transitions without a warning, because
  state 6 then occurs as a previous state.
- `sim_markov(times = 1:28)` takes a vector of times instead of a count, as
  the maintainer suggested, so that it matches `sops(times = )`: one
  transition per value, with the value passed to `lp_function` as `t`. The
  state matrix is indexed by position, so `times = 1:n` reproduces
  `follow_up_time = n` exactly (9 reference calls covering all presets,
  `baseline_data`, decay, custom `absorb`, `prepare_markov_data()` and
  `time_in_state()` gave `identical()` results before and after). The
  candidate names `n_times` and `max_time` for a count were rejected along
  with the count itself.
- `compare_se_orm_vglm()` keeps its argument names `orm_fit` and `vglm_fit`,
  which say which fit goes where. The maintainer decided it does not need to
  be exported; the tests still use it.
- `time_in_state(state_sets)` keeps taking a single set of states (default
  `1`); only the name changed.
- `prepare_markov_data()` gains `y_var` and `p_var`, as in `mostm()`, instead
  of fixing the column names to `y` and `yprev`.
- Left as they are: `type` (robust covariance type in `mostm()`,
  `get_vcov_robust()` and `robcov_vglm()`) and `method` (correlation method in
  `plot_correlation()` and `plot_variogram()`, as in `stats::cor()`), and `x`
  in the plots that also take observed data. Already settled on `main` before
  this entry: the `adjust` alias for `cadjust` was removed (d3442c6), and the
  `id_var` defaults of `plot_correlation()` and `plot_variogram()` were made
  `NULL`.

## 2026-11-13: Patients without a fitted row are named at the fit and left out of resamples

**Decided.** `mostm()` warns when a patient loses every row to missing values
in model variables and names those patients. The stored refit data holds only
patients with at least one fitted row, so the bootstrap and the fractional
weighted bootstrap resample the cohort the estimate uses.

**Why.** The estimate already averaged over fitted patients only, while each
resample brought the other patients back; prediction then refused their rows
and every draw failed (80 patients, 3 without `age`: 20 of 20 draws). The
maintainer wants the user told when the model is fitted, not at the bootstrap.

**Details.** A missing response or previous state on every row counts as well
as a missing predictor. Patients who lose only some rows are not named.
Patients excluded by `subset` are not named, because the user left them out.

## 2026-11-13: Two review findings left as they are

**Decided.** Two findings from the review of `feature/bartisan-lessons` are
known and not fixed, because neither is serious enough to act on now.

1. **Failed simulation draws in comparison results are not summed up.** With
   `method = "mvn"`, `avg_comparisons()` (time benefit) and `comparisons()`
   drop a draw whose prediction fails, with one warning per draw that names
   the internal `soprob_markov` and no summary
   (`inferences_avg_comparisons_time_benefit_mvn()` in
   `R/sops-comparisons-inference.R`, and the matching loop in
   `R/sops-comparisons-individual-inference.R`). The bootstrap paths count
   failed draws in one warning (`keep_successful_draws()`). No realistic
   trigger is known: crossed cut-points, the one common per-draw failure, stop
   the call and are counted separately, and a finite covariance matrix gives
   finite coefficient draws. If a trigger turns up, send these loops through
   `keep_successful_draws()`.

2. **Second-order models check crossed cut-points for different histories on
   the two prediction paths.** The R recursion
   (`soprob_markov_second_order_run()` in `R/sops-engine.R`) predicts and
   checks only pairs of (state two visits back, previous state) that some
   profile can be in at that visit. The compiled path
   (`R/sops-execution-plan.R`) and the diagnostic trace predict and check
   every pair. They differ only at the second visit: there, a pair whose
   older state no profile starts in has probability 0, while from the third
   visit on every pair of non-absorbing states has some probability. So a
   call with two time points can stop on the compiled path and return SOPs on
   the R path, and a longer call stops on both but names different visits.
   Only models with non-proportional terms are affected. If this is taken up,
   make the compiled path skip pairs without probability, which also saves
   their computation. Read from the code on 2026-11-13, not reproduced by a
   run.

## 2026-11-13: Keep the new regression tests on CRAN at the edge of the time budget

**Decided.** The tests added on 2026-11-12 and 2026-11-13 that run on CRAN
stay there, although the CRAN-mode suite is now at its 60-second budget.

**Why.** The maintainer chose to keep them. Measured on a quiet machine
(Ryzen AI 9 HX 370): 57 s and 65 s with the AGENTS.md command, and 56 s in the
tests step of `R CMD check --as-cran` on a built tarball, whose whole check
took about 6.5 minutes. The 30 tests added since 12 November that run on CRAN
cost 6.1 s together; the slowest (`time_in_state()` on delta and blrm SOPs, a
second-order prediction check and a real-fit `plot_lp_difference()` test) take
0.4 to 1 s each.

**Decided against.** Skipping the slowest of them on CRAN, which would have
saved about 4 s but removed regression tests for bugs fixed this week from
CRAN's runs.

## 2026-11-13: Check prediction rows where they enter the engines

**Decided.** Prediction rows are checked and put in the form the model reads
them in one helper, `prepare_prediction_rows()` (`R/sops-dispatch.R`), called
by `predict_markov_sops()`, which every SOP route passes through, and by
`compile_sop_execution_plan()`, which the analytical inference paths call
directly. It refuses missing values in the columns the fitted formula uses
(`stop_missing_predictors()`), and turns the previous-state columns into the
model's fitted states and type (`fitted_state_values()`), refusing values
that are not fitted states. `plot_lp_difference()` makes the same check on
its `profile`. vglm designs are built with `na.action = na.pass` and refused
when they hold a missing value (`vglm_prediction_design()`), as a second line
of defence.

**Why.** A missing covariate made vglm drop the row and return another
profile's probabilities, and a profile factor with only its own states made
the recursion's later previous states NA on every engine. The rows are
checked after `variables` has set its columns, because a column that
`variables` sets may be missing in `newdata` without harm. The previous-state
columns are converted only in the rows handed to the engines, so the
profile columns that results copy keep the user's types.

**Decided against.**
- Checking in `resolve_markov_source_data()`, where absorbing starts are
  refused: it sees `newdata` before `variables` sets its columns, so it would
  refuse `avg_comparisons(variables = "tx")` on profiles with a missing `tx`.
  The cost is that the error counts prediction rows, which `variables`
  multiplies, rather than the user's profiles.
- Taking the type and levels from the model at each of the dozen places the
  recursion builds a previous-state column: converting the starting rows once
  fixes them all, and new engines can't miss it.
- Converting the columns in the user's `newdata`: results copy the profile
  columns, so a character `yprev` would come back as a factor.

## 2026-11-13: Remove the score bootstrap

**Decided.** The score bootstrap, hidden from `inferences()` since 2026-11-09,
is deleted with its tests: the internal `inferences_score_bootstrap()`,
`generate_score_bootstrap_draws()`, and the `score_weight` draw column. MVN
draws no longer carry patient weights. `inferences(method = "score_bootstrap")`
still stops, with an error that says the method was removed and names the
remaining ones. This carries out the retirement decided on 2026-11-12 in
"Leave the user's parallel plan alone; retire the score bootstrap".

**Why.** The maintainer was never sure that the score bootstrap has a sound
theoretical basis, or where it would fail and where it would not, so it was
never planned for release.

**Decided against.** Keeping the code as an unexported function, as it was
from 2026-11-09. Reason not recorded beyond the doubts above.

## 2026-11-13: Move `absorb` and `gap_var` into `mostm()`, and remove `time_covariates`

**Decided.** The absorbing states and the column with the time since the
previous visit are given once, to `mostm(absorb = , gap_var = )`, recorded in
the fit's settings and checked when fitting. The prediction functions
(`sops()`, `avg_sops()`, `state_time()`, `avg_state_time()`, `comparisons()`,
`avg_comparisons()`, `soprob_markov()`, `plot_lp_difference()`) and the model
plots (`plot_transitions()`, `plot_correlation()`, `plot_variogram()`) lose
`absorb`, `gap_var` and `time_covariates`; the plots only used them for
fitted models. `time_covariates` is removed: time terms are written inline in
the formula. The maintainer decided:

- Absorbing states are never worked out from the data, and there is no
  per-call `absorb`: first-passage probabilities (treating a non-absorbing
  state as absorbing at prediction time) are not wanted.
- The first transition keeps `times[1]` as its gap, the time since time 0,
  also when supplied `newdata` starts at a later visit. The rule is accepted
  and documented in `?mostm` and in "Choosing visits" of `?sops`.
- With factor time there is no longer a way to give each visit's gap, so
  `gap_var` with factor time is refused.

`mostm()` refuses `absorb` labels that are not states of the response and
fitted rows whose previous state, or for a second-order fit the state two
visits back, is absorbing. It warns (class
`mostr_warning_outcome_only_states`) about a state that occurs as an outcome
but never as a previous state and is not in `absorb`; it does not change the
fit. It refuses a `gap_var` column that is not numeric, or that differs from
the time since the patient's previous row on any row after a patient's first
(relative tolerance `sqrt(.Machine$double.eps)`). With `engine = "orm"` or
`"blrm"` it refuses `splines::ns()`, `splines::bs()` and `stats::poly()`
(other than `raw = TRUE`) for any variable.

**Why.** Two silent wrong answers:

- With a numeric previous state (for example `rcs(yprev, 4)`) and `absorb`
  left out for death, dead patients moved back to state 7: in the simulated
  trial measured on 2026-11-12, the day-14 probability of death was 0.012
  instead of 0.057. A factor previous state stops at prediction because the
  model has no coefficient for death as a previous state; a numeric one
  extrapolates without a message. Recording `absorb` on the fit lets
  `mostm()` warn about it once, where the data are at hand.
- rms evaluates `ns()`, `bs()` and orthogonal `poly()` again on the
  prediction rows and gets another basis, without an error. Measured on
  2026-11-13 (`benchmarks/local/settings-refactor/spline-covariates.R`, 300
  simulated patients, `ns(age, 3)` etc. for a covariate, 40 supplied
  profiles): the orm design matrix differed from the fitted one by up to
  0.42 (`ns`), 0.38 (`bs`) and 0.50 (`poly`), and the average SOPs by up to
  0.042, 0.033 and 0.038; one profile with `poly()` failed with an error.
  `rms::predictrms()`, which the blrm route uses, gave the same differences.
  `rms::rcs()` and `rms::pol()` agreed exactly. With `engine = "vglm"`, which
  keeps the fitted `predvars`, the SOPs agreed to 3e-16
  (`spline-covariates-vglm.R`), so vglm is not refused.

Inline time terms replace `time_covariates`. Measured on 2026-11-12 (SOPs and
delta standard errors compared with precomputed columns passed through
`time_covariates`): identical for `log(time)`, `rms::pol(time, 2)`,
`as.numeric(time > 7)`, `rcs()`, `lsp()`, and vglm with `splines::ns(time, 3)`.
orm with `splines::ns(time, 3)` fitted but prediction failed with "all
interior knots match left boundary knot", because rms evaluates `ns()` again
on the new data (now refused at fit time); `I(time > 7)` makes `rms::orm()`
itself fail. A `gap_var` that is checked against the time column catches a
gap recorded in another unit than time, which would otherwise be fitted and
predicted on different scales.

The 97 saved outputs of
`benchmarks/local/settings-refactor/baseline-before-move.R` (on `40480f3`)
and of its translated copy `baseline-after-move.R`, which passes `absorb`
and `gap_var` to `mostm()` and replaces the `time_covariates` spline columns
by `rms::rcs(time, 3)` inline, are identical with `identical()`
(`compare-move.R`), including the SOPs, draws and covariances of the
inline-term fit. The only difference in the full objects is the coefficient
names stored with that fit's delta-method result (`time`, `time'` instead of
`time_lin`, `time_nlin`). The gap fit in both scripts uses data whose gap
equals the time since the previous row; the grid data's own `gap` column did
not, so the test grid's gap set-up now spaces its visits at times 1, 2, 4, 5,
7, 8 with matching gaps.

**Decided against.** Inferring absorbing states from the data (a state seen
only as an outcome): a rare state seen only at a last visit would be
declared absorbing without the user knowing, so the check only warns. A
per-call `absorb` for first-passage probabilities: not wanted, and it would
predict from transitions the model was fitted on as if they could not
happen. Keeping `time_covariates` for factor-time gaps: the only remaining
use, and it kept a second way to set visit-specific columns that the
execution plans, delta method, bootstrap replays and diagnostic traces all
had to carry. Refusing `ns()`, `bs()` and `poly()` only on the time variable:
the measurement showed the same wrong answer for any covariate. Changing the
fit when the warning fires: the user decides whether the state is absorbing.

## 2026-11-13: One positive-definiteness rule for the orm and vglm robust variance

**Decided.** `orm_model_bread()` and the vglm checks of `vcov(fit)`, the
chosen bread and the observed information use one helper,
`markov_correlation_positive_definite()` in `R/robcov_orm.R`. It refuses a
matrix with a non-positive diagonal entry and otherwise checks the
correlation matrix: the smallest eigenvalue must exceed p * 1e-10 * max(1,
largest), the orm rule. `robcov_vglm()` now inverts `vcov(fit)` with
`chol2inv(chol())` instead of `solve()`.

**Why.** vglm checked the raw matrix with tolerance 100 * eps * p * max(1,
largest), so the two engines disagreed (measured with 3 coefficients):

- a covariance with correlation eigenvalues 2.07 and 1.3e-11 (built from
  eigenvalues 2, 1 - 1e-11 and 1e-11): orm refused, vglm accepted;
- `diag(1e-16, 3)`: orm accepted, vglm refused, although its correlation
  matrix is the identity.

On a real fit (40 simulated patients, `ordered(y) ~ time + tx + yprev + bmi`,
12 coefficients) the smallest correlation eigenvalue of `vcov(fit)` is 0.0039,
5e5 times above the cut-off, and it stays there when `bmi` is multiplied by
1e-6 or 1e6; the old raw rule refused both. With `bmi` multiplied by 1e-6 the
vglm fit now works and its conditional delta standard errors match the unit
scale to a relative 1e-10. With `bmi` multiplied by 1e6, `solve()` refused
`vcov(fit)` (reciprocal condition number 2e-18 on the raw scale), hence the
Cholesky inverse; that fit still stops, now at the observed information,
because the finite-difference step of the observed bread,
eps^(1/3) * max(1, |coefficient|), is 6e-6 for a coefficient of 1e-7 and moves
the linear predictor by up to 157. That step is a separate problem, not changed
here.

**Decided against.** Keeping the raw rule for vglm: it makes the result depend
on the units of the covariates. Two separate copies of the correlation rule:
the two had already drifted apart once.

## 2026-11-12: Keep the blrm options as separate arguments

**Decided.** `n_draws`, `seed`, `include_re`, `return_draws` and `conf_level`
stay separate arguments of the prediction functions instead of moving into
one control list.

**Why.** marginaleffects, whose interface mostr follows, keeps such options
as separate arguments, and a list would hide them from autocompletion and
from the help page's argument list.

**Decided against.** A `blrm_control()` list: it would shorten the argument
lists but make the options harder to find, for no gain in what users can do.

## 2026-11-12: Remove the column-name and state arguments from the prediction functions

**Decided.** `sops()`, `avg_sops()`, `state_time()`, `avg_state_time()`,
`comparisons()`, `avg_comparisons()`, `soprob_markov()` and
`plot_lp_difference()` no longer have `id_var`, `time_var`, `p_var`, `p2_var`
and `y_levels`. They take them from the settings that `mostm()` records on the
fit, and passing one is an error that says so. `plot_transitions()`,
`plot_correlation()` and `plot_variogram()` keep them, because they also plot
observed data, where nothing else names the columns; for a fit they still
default to the fit's values and refuse a contradiction, now also a `y_levels`
with a different number of states.

**Why.** Since the settings object, these arguments could only repeat what
the fit records: every model-based function accepts only `mostm()` fits, and a
different value was refused. Keeping them meant documentation, contradiction
checks and argument threading for no choice the user could make. Removing them
before the first CRAN release needs only a NEWS entry; after it, a deprecation
cycle. The test fixtures that are not `mostm()` fits now record settings as
`mostm()` does (`with_fit_settings()` in `tests/testthat/helper-mocks.R`).

The 97 saved outputs of `benchmarks/local/settings-refactor/baseline.R`
(before, on `6c4f0c4`) and of its translated copy
`baseline-after-remove-args.R` are identical with `identical()`, except one:
the call that passed `y_levels = 1:4` now returns the fit's state labels, a
factor of `"1"` to `"4"`, in `state` instead of integers; its estimates and
all other columns are identical (`compare-remove-args.R`).

**Decided against.** Deprecating the arguments first: the package has no
released users. Keeping `y_levels` for the type of the `state` column: the
type can be changed after the call, and keeping one argument would keep the
contradiction checks for it. Removing the arguments from the three data plots
too: for observed data they are the only way to name the columns.

## 2026-11-12: Size limits measured; two defaults open

**Decided.** The size limits stay as they are for now, with comments that
state what each bounds and what was measured. Whether to change two of them is
open (below).

**Why.** None had a recorded reason; all came over from markov.misc without a
measurement. Measured Nov 2026 on an installed build (Ryzen AI 9 HX 370, 32 GB;
scripts and tables in `benchmarks/local/thresholds/`):

- `mostr.max_batched_design_rows = 2e6`: the batched design build is faster
  only below about 25k rows per visit; from 50k it is 1.3 to 1.9 times slower
  with up to 1.8 times the peak memory (it subsets one data frame with
  duplicated rows, which makes unique row names). Proposed: 5e4. Open.
- `mostr.second_order_working_bytes = 256 MiB`: the chunking counts only the
  transition probabilities, so peak use is about 6 times the budget, and
  smaller chunks cost no time. Proposed: 32 MiB, or counting each pair's design.
  Open.
- `mostr.execution_plan_max_bytes`, `mostr.delta_max_bytes` and
  `mostr.posterior_working_bytes` (256 MiB each): reasonable. The plan budget
  is conservative: above it MVN inference ran 3.6 times slower in the R engine,
  and delta inference stops.
- `mostr.blrm_chunk_size = 10`: a fallback no package caller reaches; 10 is
  within about 8% of the fastest chunk size.

**Decided against.** Changing defaults inside a comment-only change: a changed
default needs its own check that results are identical.

**Update 2026-11-13.** The maintainer decided to change both:
`mostr.max_batched_design_rows` is now `5e4` and
`mostr.second_order_working_bytes` 32 MiB. All the size options are now
documented on one help page, `?mostr_options` (before, only
`mostr.delta_max_bytes` had a page); the blrm chunk sizes stay undocumented
because they only tune speed. Check (`benchmarks/local/thresholds/identical-defaults.R`,
saved before and after the change): a first-order orm call with 1e5 design rows
per visit (batched before, one previous state at a time after), a 1e4-row
control, and delta and MVN inference on the large call gave `identical()`
outputs. A second-order orm call forced to the R engine with 20,000 profiles
(36 state pairs per chunk before, 11 after) differed by at most 5.6e-17, about
one rounding step of a double, because the sums over state pairs are added in
another order.

## 2026-11-12: Recommend `"LM"` only with `maxit = 100`

**Decided.** When `rms::orm()` fails, the error suggests
`opt_method = "LM", maxit = 100`, `scale = TRUE`, removing nearly collinear
covariates, or merging rare states. The README example passes `maxit = 100`.

**Why.** rms 8.2-0 changed LM to relax its damping by 1.5 instead of 10 after
an accepted step (upstream: the old rule could cycle on an ill-conditioned
data set). LM then often needs more than the default 30 iterations. On
simulated ACTT-2 data (25 seeds per setting), LM with `scale = TRUE` failed in
up to 16 of 25 small data sets and 4 of 100 README-sized ones under rms 8.2-1,
and never under 8.1-1. With `maxit = 100` it converged everywhere, in at most
98 iterations. Under 8.1-1 the default Newton-Raphson algorithm failed on small
data sets with no finite estimates, where LM succeeded, so LM stays the
suggested alternative. Scripts: `benchmarks/local/lm-convergence/`.

**Decided against.** Dropping the LM suggestion: it still rescues fits the
default algorithm cannot. Recommending LM without `maxit`: it fails often
under rms 8.2. An upstream report to rms is drafted but not filed.

## 2026-11-12: Cluster-corrected robust variance by default

**Decided.** Keep `cadjust = TRUE` (multiply by G / (G - 1), G = number of
patients) as the default for patient-clustered variances, with `type = "HC0"`.

**Why.** It is the default of `sandwich::vcovCL()` for models other than `lm`;
mostr's four type and cadjust combinations agree with `vcovCL()` on a binary
logistic model to glm's convergence tolerance. It also makes the conditional
variance equal `cov(influence) / G`, the convention of the unconditional
variance, which the identity test relies on. `rms::robcov()` applies no factor,
so mostr's standard errors are sqrt(G / (G - 1)) times larger than rms's.

**Decided against.** Following `rms::robcov()` (no factor). Reason recorded
only now; the default dates from the first commit.

## 2026-11-12: Leave the user's parallel plan alone; retire the score bootstrap

**Decided.** The bootstrap currently replaces the user's future plan with
`callr` for the run and restores it afterwards. It should not touch the user's
plan; this is fixed together with the switch to mirai (issue #27), not
separately. The score bootstrap, already hidden from `inferences()`, will be
retired, so its probability clipping gets no comment.

**Why.** Changing global state inside a function, even temporarily, surprises
users and interacts badly with their own parallel set-up; the backend switch
rewrites the same code anyway.

**Why `callr`.** The maintainer chose `future.callr::callr` over other future
backends because with them parallel runs ran out of memory and workers did not
shut down quickly enough; with `callr` this happened less. Not measured: this
rests on the maintainer's experience.

**Restoring the plan is CRAN-safe until then (checked 2026-11-12).** All three
places that switch the plan (`apply_to_bootstrap()`, `apply_to_fwb_bootstrap()`
and `apply_sop_simulation_draws()`) register `on.exit()` before running, so
the plan is restored after an error inside a worker too. Tried with a
sequential, a `multisession` (2 workers) and a `callr` (3 workers) plan, each
with an error in one draw. One gap was found and fixed: they saved the plan
with `plan()`, which returns only the outer level, so a nested plan such as
`list(multisession, multisession)` came back with its inner level dropped.
They now keep the value of `plan(callr, ...)`, which is the whole previous
plan. Tests use at most 2 workers, within CRAN's limit.

## 2026-11-12: Ship one vignette; the other articles are website-only

**Decided.** The package ships only `vignettes/mostr.Rmd`, the get-started
guide. The nine longer analyses are pkgdown articles in `vignettes/articles/`,
which `.Rbuildignore` excludes, so CRAN never builds them. Help pages, the
README and messages link to their website URLs.

**Why.** One `R CMD check --as-cran` with vignettes took 13.7 minutes on the
development machine (busy with other R processes), against CRAN's limit of
about 10. Rebuilding the vignettes took 7.1 minutes of that; four of them took
70 to 92 seconds each. Tests in CRAN mode were already cut to about 50 seconds,
so vignettes were the remaining cost. Many packages, the tidyverse among them,
ship few vignettes and keep the rest on the website.

**Decided against.** Shipping saved results that the vignettes load instead of
recomputing (bartisan's approach): it keeps the vignettes installed, but the
saved results must be regenerated whenever the output changes. Gating the heavy
chunks behind an environment variable, as the Bayesian article does: an
installed vignette would then show code without its results.

## 2026-11-12: Keep a tracked record of decisions

**Decided.** Record decisions in this file and state, before a simulation or
benchmark runs, the claim, the measurement and what each outcome would mean
(rules in `AGENTS.md`).

**Why.** Earlier reasoning lived in gitignored folders, out of reach of
co-authors and cloud agents. A comparison with the bartisan package found
its tracked development records (for example its log of each CRAN rejection
and fix) useful evidence that mostr lacked.

**Decided against.** Keeping notes in `design/` only, because nobody else can
read them. A task log as long as bartisan's (about 10,000 lines): copy the
habit at a much smaller size.

## 2026-11-12: Rename the R engine and remove dead C++ routines

**Decided.** `soprob_markov_reference()` is now `soprob_markov_r_engine()`.
`cpp_markov_propagate()` and `cpp_normalize_probability_array()` are deleted.
Test-only delta helpers moved from `R/` into the test oracle helper. The Hmisc
comparison tests skip when Hmisc is not installed (`2d6a2a6`).

**Why.** The R engine runs in production (for `blrm` fits and designs too large
for the compiled path) and shares code with the compiled path, so the word
"reference" wrongly suggested an independent check. The two C++ routines had
no callers, and no planted bug targeted them.

## 2026-11-11: Validate the unconditional variance with a study, not with tests

**Decided.**
- No package tests that compare bootstrap, FWB or score-bootstrap standard
  errors with unconditional variance, and no coverage tests.
- Instead, a fast test of the exact identity: unconditional variance =
  conditional variance + the variance between patients' predictions + twice
  their covariance with the coefficient influence, all divided by n. It needs
  no random draws and runs on CRAN
  (`test-sops-delta-unconditional-identity.R`).
- A slow test (`MOSTR_RUN_SLOW=true`) of MVN draws against conditional delta
  standard errors, both given the same small covariance
  (`vcov = 1e-3 * fit$var`), with a 2% tolerance (`test-slow-mvn-delta.R`).
- A one-off validation study, rerun only when the unconditional variance code
  changes (`R/sops-delta-unconditional.R`, `R/sops-delta-inference.R`,
  `R/sops-delta-comparisons.R`, `R/sops-delta-avg-time.R`). Its script and
  results are local, in `benchmarks/local/validation-unconditional/`.

Committed in `5d1bbb0`.

**Why.** Comparisons with bootstrap and coverage simulations are too slow and
too noisy to be tests. MVN standard deviations do not converge to the delta
standard error as draws increase: MVN passes draws through the nonlinear
recursion, while the delta method uses a linear approximation. With a small
covariance the two must agree, and the Monte Carlo error of a standard
deviation from B draws is about 1/sqrt(2B) relative (0.5% for B = 20,000).

**Results of the study** (500 patients, B = 5000 bootstrap draws, 1000
repetitions, orm and vglm; acceptance bands written down before each run):
- Every band passed. Bootstrap and FWB standard errors divided by the
  unconditional delta standard error had medians 0.99 to 1.01, and every cell
  was within 0.978 to 1.035.
- Unconditional 95% intervals covered the population value 94.4% to 95.0% of
  the time on average (cells 92.9% to 96.4%).
- With starting state and treatment only, unconditional variance was within
  0.3% of conditional variance, so a second scenario with a patient covariate
  was added, with its bands written down before it ran. There, conditional
  intervals covered the population value only 91.4% of the time for SOPs and
  93.1% for contrasts (83.8% in one cell), while unconditional ones stayed at
  95%. This is why unconditional variance is the default for averages.
- The identity holds to a relative error of about 1e-14 for orm and 1e-12 for
  vglm. vglm's summed scores are 0.013, not 0, because VGAM stops iterating
  earlier; the test therefore asks for 1e-8. A planted 1% error fails it.

**Decided against.** The test-type comparisons listed above. A second-order
set-up for the MVN test, because delta inference supports first-order models
only.

## 2026-11-11: Identify states by label, never by position

**Decided.**
- Bootstrap refits keep the original state labels and numbers and only drop
  empty factor levels (`1c7a164`).
- `inferences(method = "bootstrap")` stops before refitting when some resample
  lacks a state that a supplied profile starts in, and recommends
  `method = "fwb"`.
- `variables` that set the state two visits back (`p2_var`) allow only
  conditional variance, like `variables` that set `yprev`.
- Values that `variables` gives the previous state mean the state whose label
  they match, whatever their type (`dc5fd49`).

**Why.** A resample without state 2 was refitted with states 1, 3, 4 renamed
1, 2, 3, while supplied profiles kept their labels. Profiles were then
predicted from the wrong state without any message, and `by` averages put
state 3's probability under state 2. For matching `variables` by label, the
reason is not recorded beyond the commit message.

**Decided against.** Dropping the affected bootstrap draws instead of
stopping: the maintainer chose to stop. The reason, as for per-profile
`comparisons()` (2026-10-17 entry): a supplied profile that starts in a state
missing from a resample has no prediction in that draw, and dropping the draw
would silently rest the interval on the resamples that happen to contain the
state. Checked 2026-11-13 (200 patients, a state 5 patients were ever in):
averages over the stored patients ran and gave that state probability 0 in
resamples without it, while supplied `newdata` with a profile starting there
stopped because 2 of 200 resamples lacked the state. A resample lacks a state
that m patients were ever in with probability about e^-m, so with m = 5 and
1,000 draws the call almost always stops; with m = 10 it stops about 4% of
the time. (For `by` groups,
the 2026-10-17 entry rejected dropping because the interval would silently rest
on fewer resamples.)

## 2026-11-11: Consolidate tests only when no planted bug is lost

**Decided.** Tests were merged into tables by file group, from 699 to 502 tests
(`bca6836`). The rule: run the planted-bug checks before and after, and no
planted bug may go from caught to missed. All 27 planted bugs were still
caught. These must not be merged away:
- each C++ routine tested against its own pure-R reference
  (`test-sops-native-reference.R`), and the Hmisc comparisons, which are the
  only tests that catch several planted bugs;
- finite-difference and patient-weight-refit checks, the fresh-process test of
  `mostm()`, random-number-stream tests.

**Why.** Merging can silently lose protection. Line coverage cannot show this:
it stayed at 89.3% while five more planted bugs became caught.

**Decided against.** Judging consolidation by the number of tests or by line
coverage.

## 2026-11-11: Bootstrap refits leave the rms `datadist` alone

**Decided.** `inferences()` no longer has `update_datadist`. Refits run with
the `datadist` option unset and restore it afterwards (`50ba8b2`).

**Why.** mostr never needs a `datadist`. Refits used to create a `dd` object in
the global environment, and `update_datadist = FALSE` together with a
`datadist` option naming a missing object made every refit fail.

## 2026-11-10: Choices made while building the refusal table

**Decided** (committed in `481ee0d`):
- A comparison of a variable the model does not use is 0 (1 for a ratio), and
  its standard error, test and interval are `NA` with every method, as in the
  marginaleffects package. Previously the standard error was 0 and the test
  statistic `NaN`.
- `use_coefstart = TRUE` is an error unless the fit used `engine = "vglm"`, and
  with `method = "mvn"` or `"delta"`. Only vglm refits take starting
  coefficients, and mvn and delta do not refit, so the argument was silently
  ignored.
- A numeric `yprev` whose absorbing state is left out of `absorb` is the
  user's error and is not refused. Reason not recorded.
- No check with 30 states: dropped as unnecessary.

**Deferred.** Refusing time, gap and time-covariate columns in `variables`
(issue #29, "not now": the maintainer trusts users not to put time columns
in `variables` for now). Slow `interpolate_sops()` (issue
#28).

## 2026-11-10: A CRAN release is planned

**Decided.** A first CRAN release is planned; its timing and steps are not
decided. Until then:
- a test runs on CRAN only if it passes for any seed; heavy grids and refits
  skip on CRAN or go into `test-slow-*.R` files;
- new NEWS entries go under `# mostr (development version)`, above 0.2.0;
- the examples in `\dontrun{}` must run before a first submission (issue #26).

**Why.** Adopted from bartisan, whose second CRAN submission was rejected for
running over 10 minutes on Windows. mostr's Windows check on GitHub already
takes 7.5 minutes with vignettes off, so the time budget is tight. The reason
for the any-seed rule itself is not recorded.

## 2026-11-10: Where the bartisan lessons are done

**Decided.** The test overhaul and bartisan lessons 2, 4, 5, 7, 8, 10 and 11
are done on `feature/bartisan-lessons` and get no GitHub issues. Lessons 3, 6
and 9 became issues #26 (runnable examples), #25 (bartisan as a fitting engine)
and #27 (let the user choose the parallel backend). On 2026-11-08 it was also
decided that bugs found by the overhaul are fixed on the same branch.

**Decided against.** A separate `fix/` branch per bug, as the test overhaul
plan had proposed: the maintainer's preference, which they see no need to
justify.

## 2026-11-09: Behaviour for the problems found by the test overhaul

**Decided** (committed in `c7cfac1`):
- **Absorbing starting states are refused.** First-order models predicted a
  move out of the absorbing state for such patients (0.199 at visit 1 with a
  numeric `yprev`; a factor `yprev` failed with an unrelated error), while
  second-order models kept them there with probability 1.
- **Unconditional variance is refused for every fit with case weights.** The
  calculation has not been checked with weights, and engines disagreed: orm
  refused, vglm ran.
- **Averages give every profile the same weight.** Case weights are used only
  to fit the model; this is now documented. Weighting the averages by case
  weights was not chosen, to mirror marginaleffects.
- **`include_re = TRUE` is an error except for blrm fits.** It was silently
  ignored for orm and vglm.
- **Crossed thresholds stop with an error.** In a partial proportional-odds
  model, thresholds can cross for some covariate values and the model then
  gives a negative probability, so SOPs are not defined. The compiled engine
  set such values to zero and rescaled, the vglm R engine kept the negative
  value, and blrm clipped each draw; the two vglm engines could differ by 0.5.
  Every route now stops, including any MVN, bootstrap or posterior draw.
  Values between -1e-10 and 0 come from rounding and are still set to zero.
  Clipping and rescaling, and dropping draws with a warning, were rejected.
- **The score bootstrap is removed from `inferences()`.** Its code stays as the
  internal `inferences_score_bootstrap()`. The maintainer was never sure the
  score bootstrap has a sound theoretical basis, or where it would fail and
  where not, so it was never planned for release; it is being removed
  entirely (2026-11-13).

## 2026-11-09: `by` groups

**Decided.**
- When `by` names the compared variable (`variables = list(tx = c(0, 1))`,
  `by = "tx"`), patients are grouped by their observed value for every
  estimand (`d1ed9b8`). SOPs and time in state had silently ignored the
  grouping, while time benefit already followed the `comparisons()` help.
  `avg_sops()` and `avg_state_time()` refuse `by` on a variable they set.
- A missing value in a `by` column among the averaged profiles is an error
  (`8c601b9`). Those profiles had been left out of every group, which changed
  who was averaged. Restricting `by` to model variables was rejected; reason
  not recorded.
- `inferences(method = "delta")` keeps refusing `by` for now. An investigation
  found both variances feasible (about 2 to 3 days): conditional variance from
  each group's averaged derivatives, which matched `newdata` restricted to the
  group exactly; unconditional variance from influence terms centred within
  the group, with the variance taken over all n patients, which agreed with
  score and patient bootstraps. Treating a group as if it were the whole cohort
  overstates standard errors by 30% to 90%. If built: ship both variances
  together and refuse unconditional variance for groups of fewer than two
  patients. Whether to build it is not decided.

## 2026-11-09: `mostm()` requires `id_var`

**Decided.** `id_var` is required for every engine, and code no longer falls
back to a column called `id` (`3e7868f`). orm and vglm fits always carry the
patient-clustered covariance.

**Why.** Fits without `id_var` only warned. Averages then failed when the
patient column had another name, and both bootstraps silently clustered on any
column called `id`.

**Decided against.** Keeping the warning.

## 2026-11-08: Fit orm examples with the default optimizer

**Decided.** Examples fit orm with the default optimizer, not
`opt_method = "LM"` (`4f59e46`).

**Why.** Under rms 8.2.1, `"LM"` stops after 30 iterations without converging
on the 40-patient ACTT-2 example, so R CMD check failed on every platform. The
default optimizer converges under rms 8.1.1 and 8.2.1 with the same
coefficients.

## 2026-11-07: Test plan: independent checks first

**Decided.**
- Every model set-up of a shared grid (`helper-grid.R`) is checked first
  against independent references: a readable loop that calls no package code
  and takes transition probabilities only from the fitting package's
  `predict()` (`helper-slow-loop.R`), and numerical derivatives. Checks that
  compare two routes through the package come second (`2ff2d7f`).
- Fewer tests come mainly from merging similar tests into tables, not from the
  grid.
- Planted bugs, run before and after every step, are the safety net
  (`benchmarks/local/mutation/`).
- Real blrm fits run only with `MOSTR_RUN_SLOW=true`.

**Why.** Measured on 15 planted bugs: checks that compare two routes caught 5;
adding independent checks raised that to 12. A comparison of two routes cannot
see a bug that affects both equally. The readable loop also lets a maintainer
check the SOP recursion without reading the C++. The new tests caught all 20
planted bugs, against 15 before.

**Decided against.** A grid of route comparisons only. Line coverage as the
measure of protection.

**Not true, so not to be tested:** percentile intervals need not contain the
estimate; the unconditional standard error is not always at least the
conditional one; MVN standard deviations do not converge to the delta standard
error; posterior medians and limits need not sum to one; weighted-draw
identities do not hold for ratios.

## 2026-11-07: Reject random effects; support for them paused

**Decided.** `mostm()` rejects `cluster()` and `mix_re()` terms for orm and
vglm, and `mix_re()` and prefixed `cluster()` for blrm (PR #18). Support for
rms 8.2 random effects is paused until it becomes relevant.

**Why.** Without the check, random-intercept orm fits were accepted silently:
SOPs were computed at a random effect of zero, which overstated treatment
effects by 4.5 to 17 percentage points, standard errors were wrong, and FWB was
biased. In simulations (2026-10-20), a fixed-effects fit with
patient-clustered standard errors was about as efficient for SOP treatment
effects as the marginal random-intercept fit, with 1 to 2 points of bias, so it
stays the recommended approach. Still to check: a simulation where the starting
state is correlated with the random effect.

## 2026-11-07: bartisan as a fitting engine: explored, not built

**Decided.** Nothing implemented; tracked in issue #25.

**Why.** Reading bartisan 0.1.0's source (not run): complete-data fits are
possible with `bcf(family = ordinal(), propensity = FALSE)`; the default
propensity model would use `yprev`, which is measured after randomisation.
SOPs would need a new route from draws of the linear predictor and cut-points.
Missing states cannot be handled through `custom_family()`; they need sampling
of hidden paths in a fork of bartisan's C++, or an R loop that imputes paths and
refits.

## 2026-10-28: Missing-state fits: start fit and optimizers (paused)

This work is on `feature/mostm-missing-states`, not on main.

**Findings.** All optimizers reached the same maximum from a start without an
engine fit, so starting values do not matter. SQUAREM cut EM steps about
fourfold when 95% of the information was missing, but gave no gain (1.1 times,
within noise) for 10,000 patients, 10 states, 28 days and 10% missing, where EM
needs 2 steps and the orm start fit (about 6 seconds) dominates. A "bridged
pairs" start fit, which would remove the need for transitions with both states
observed, worked in an in-memory patch but is not implemented.
`rms::orm()` fits `Ocens(-Inf, b)` with one state too few (confirmed on rms
8.2-1); `mostm()` is unaffected because it reads `Ocens()` itself. Not reported
upstream yet: the maintainer wants to investigate it in more detail before
opening an issue on the rms GitHub repository.

**Decided against, for now.** SQUAREM, because it gave no measurable gain at
realistic amounts of missing data.

## 2026-10-27: Missing states are part of `mostm()`, not a separate engine

On `feature/mostm-missing-states`.

**Decided.**
- `mostm(missing_states = 1:7)` or an `Ocens()` response switches orm, vglm
  (including partial proportional odds) and blrm to fits on the observed data.
  The default, `NULL`, uses complete rows and warns about dropped rows.
- `Ocens()` overrides `missing_states` row by row.
- A missing state can never be absorbing, so there is no `absorbing_state`
  argument; if the concept is needed, call it `absorb` as in `sops()`.
- With nothing missing, results must equal the plain fit.

**Why.** One implementation per engine. A patient lost to follow-up should
stop having rows, not enter an absorbing state.

**Decided against.** Separate `orm_markov_ml()` and `blrm_markov_ml()`
functions.

## 2026-10-27: Seeds and `datadist` with `mostm()`

**Decided.** The blrm sampler's seed goes in `sampling.args` (`8ad4de3`). The
README and vignettes no longer set up a `datadist` (`156ac4e`).

**Why.** `rmsb::blrm()` passes other arguments only to its optimizer, so a
`seed` given to `mostm()` never reached Stan. mostr's fits, SOPs, inference
and plots never use a `datadist`; only rms's own summaries do.

## 2026-10-26: One fitting function, `mostm(engine = )`

**Decided.** `mostm()` replaces `orm_markov()`, `vglm_markov()` and
`blrm_markov()` (issue #11). Shared arguments are named and checked once;
engine arguments go through `...`. With `engine = "vglm"` and no `family`, the
proportional-odds model that orm fits is used. `weights`, `type` and
`cadjust` are errors for blrm. Bootstrap refits do not compute
patient-clustered standard errors. The version became 0.2.0, as planned for
when comparisons landed.

**Why.** One place for shared arguments and their checks. `rmsb::blrm()` has
no row weights, and Bayesian fits take their uncertainty from the posterior.
Only the original fit uses the clustered standard errors.

**Decided against.** Keeping the three wrappers.

## 2026-10-23: Wald intervals from draws are centred on the point estimate

**Decided.** Draw-based Wald intervals use the point estimate as their centre
(`348901e`).

**Why.** Some were centred on the mean of the draws, which differs from the
point estimate, so the estimate was not in the middle of its interval.

## 2026-10-20: Warn when `times` skips fitted visits

**Decided.** `sops()` and related functions warn when `times` leaves out fitted
visits, is not increasing, or (for stored profiles) does not start at the
first follow-up visit (`e405750`).

**Why.** The recursion takes one transition per value of `times`, so
`times = c(1, 7, 14)` with daily visits silently gave the probabilities after
1, 2 and 3 transitions, labelled 1, 7 and 14.

**Decided against.** An error instead of a warning; reason not recorded.

## 2026-10-19: Simulators become `sim_markov(preset = )`

**Decided.** `sim_markov()` replaces the four trial simulators. The `"actt1"`
preset is the ACTT-2 transition model with ACTT-1's reported starting states
and the death threshold raised from -22.0693 to -21.4071, which gives 18%
control-arm deaths by day 28 by exact calculation (`44a87fb`).

**Decided against.** Keeping the Rohde et al. ACTT-1 model; reason not
recorded.

## 2026-10-17: `by` follows marginaleffects

**Decided.**
- Every summary comes in a pair (`sops()`/`avg_sops()`,
  `state_time()`/`avg_state_time()`, `comparisons()`/`avg_comparisons()`)
  that reads `by` as marginaleffects does (`66566f6`, `035c099`).
- The ordinary bootstrap stops when a resample lacks every patient of a `by`
  group, and points to FWB (`5b62643`).

**Why.** The commits name matching marginaleffects, which inspired mostr's
interface, as the goal; nothing more is recorded. A missing group had no
estimate in that resample, so its interval silently rested on fewer
resamples.

**Decided against.** Dropping such resamples. The ordinary bootstrap for
`comparisons()` per profile was not offered. The maintainer's reason
(2026-11-13): an average over patients still works when a resample lacks a
rare state, because that state then simply has probability 0 and the other
patients are still predicted. A single profile that starts in the missing
state has no prediction at all in that resample, and nothing can stand in for
it, so the per-profile interval is not defined. The maintainer wants to look
at this in more detail. Checked 2026-11-13: per-profile `comparisons()`
refuses `method = "boot"` and points to FWB, which ran for a profile starting
in a state that 5 of 200 patients ever had.

## 2026-10-12: ACTT-2 model refitted with states 1 and 2 merged

**Decided.** The ACTT-2 simulation model was refitted with states 1 and 2
merged (`cf18c8e`, version 0.1.1).

**Why.** State 2 was mostly recorded only at study visits. The old fit
rehospitalized about 29% of control patients (2% observed); the new one about
2.7%.

## 2026-10-01: Waning-effect vignette kept out of the repository

**Decided.** `vignettes/waning-treatment-effect-sops.Rmd` is local only, "for
now" (`5f46e20`), because it is not ready.

## 2026-09-23: Spearman correlation by default in diagnostics

**Decided.** `plot_correlation()` and `plot_variogram()` use Spearman rank
correlation by default (`67eef4b`).

**Why.** It accounts for tied states. `method = "pearson"` gives the earlier
calculation.
