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

## 2026-12-20: Fixed 4,096-draw single-replicate RQMC default, `n_draws = NULL` contract, and single-pass per-profile chunking

**Decided.** Following review and benchmarking of the 2026-12-17 RQMC and
default-CI implementation, dropped adaptive `n_draws = "auto"` completely in
favor of a **fixed `4096L` single-replicate Correlation-PCA hash-scrambled
Sobol' RQMC default**, while keeping `ci = TRUE` on all six prediction
functions, `Version: 0.4.5`, and `Copyright: file inst/COPYRIGHTS` (keeping
`Authors@R` strictly to Johannes Schwenke and Felix Herkner):

1. **Unified string-free `n_draws = NULL` contract (`4096L` MVN, `1000L`
   bootstrap/FWB, all stored posterior draws for `borm`).** Set formal default
   `n_draws = NULL` across all six prediction functions (`sops()`, `avg_sops()`,
   `state_time()`, `avg_state_time()`, `comparisons()`, `avg_comparisons()`)
   and `inferences()`, accepting only `NULL` or a whole number (`>= 2` for
   frequentist methods, `>= 1` for `borm`; no string sentinels):
   - Frequentist MVN (`ci = TRUE` default and `inferences(method = "mvn")`):
     `NULL` resolves to `mostr_const("mvn_default_n_draws") = 4096L`, always
     drawn from a single hash-based Owen-scrambled Sobol' sequence (`1L`
     replicate).
   - `inferences(method = "bootstrap")` and `inferences(method = "fwb")`:
     `NULL` resolves to `mostr_const("bootstrap_default_n_draws") = 1000L`.
   - Bayesian `borm` models: `NULL` uses all stored posterior draws
     (`seq_len(n_total)`), and users with very large posteriors (e.g., > 4,000
     draws) can pass an explicit integer `n_draws` to subsample.
   Removed all adaptive stopping code, options (`mostr.mvn_mcse_tol`,
   `mostr.mvn_mcse_rel_tol`, `mostr.mvn_max_draws`), constants (`mvn_n_reps`,
   `mvn_init_per_rep`, `mvn_min_draws_per_rep`), warnings
   (`mostr_warning_mvn_not_converged`, `mostr_warning_mvn_cell_cap`), and
   attributes (`mcse`, `converged`), replacing `run_mvn_adaptive_draws()` with
   single-pass `run_mvn_rqmc_draws()`.
2. **Keep `ci = TRUE` across all six prediction functions, with unified
   per-profile deduplication + single-pass chunking across both MVN and `borm`
   when `return_draws = FALSE`.** Kept `ci = TRUE` as the default on all six
   prediction functions, documenting `ci = FALSE` for fast point estimates and
   before piping to `inferences()`. For per-profile calls (`sops()`,
   `state_time()`, `comparisons()`) with `return_draws = FALSE` (the default) on
   both frequentist MVN and Bayesian `borm` models, deduplicated identical
   profiles (`deduplicate_sop_profiles()` / `dedup_profile_rows(..., include_re
   = include_re)`, preserving `borm` `cluster()` groups when `include_re =
   TRUE`) and evaluated unique profiles in single-pass chunks via the shared
   `build_profile_draw_chunks()` (`mostr.posterior_working_bytes / 4` budget) —
   using `run_mvn_chunked_profile_draws()` (generating the shared `[n_draws x
   p]` coefficient matrix once, only re-summarizing earlier chunks if a later
   chunk crosses/fails a draw) for MVN and chunked `sops_borm()` /
   `borm_profile_chunked_summary()` (selecting `draw_idx` once) for `borm`.
   `mostr.max_sops_draw_cells` applies only when `return_draws = TRUE` (and
   unchunked `fwb` storage). Unused comparison variables short-circuit before
   running MVN draws.
3. **Keep default intervals on `avg_*()` as conditional variance, contrasting
   explicitly with `inferences(method = "delta")`.** Default MVN intervals on
   `avg_sops()`, `avg_state_time()`, and `avg_comparisons()` continue to
   measure conditional variance (uncertainty in the estimated coefficients while
   treating baseline profiles as given), whereas `inferences(method = "delta")`
   defaults to unconditional variance on averages (also accounting for which
   participants were sampled and their role in estimating the coefficients).
   Documented this distinction prominently in `NEWS.md`, `README.Rmd`,
   `vignettes/mostr.Rmd`, website articles, and help pages.
4. **Default `return_draws = FALSE` on `inferences()` and code-surface
   simplification.** Aligned `inferences()` formal default from `return_draws =
   TRUE` to `return_draws = FALSE` (matching all six prediction functions so
   calls like `inferences(sops(fit, ci = FALSE))` on 200 profiles chunk cleanly
   instead of aborting on `mostr.max_sops_draw_cells`; callers needing
   `get_draws()` or `interpolate_sops()` pass `return_draws = TRUE`).
   Simplified `cpp_sobol_owen_normal(n, dim, key)` to a single-key,
   single-replicate kernel (`generate_mvn_rqmc_draws()`), unified `n_draws`
   validation into `validate_n_draws(n_draws, min, default)`, routed both
   `return_draws = FALSE` and `TRUE` per-profile MVN through
   `run_mvn_chunked_profile_draws(..., keep_draws)`, moved
   `validate_prediction_ci_args()`/`apply_default_mvn_ci()` to `R/sops-api.R`,
   and removed the dead `R/sops-inference-draws.R` file.
5. **Scale-invariant PSD check and copyright attribution.** Scaled the
   negative-eigenvalue refusal threshold in `prepare_mvn_pca_plan()` by
   `max_ev * p` (`mvn_psd_neg_rel_tol = 1e-10`) rather than `max(1, max_ev)`,
   and retained `Copyright: file inst/COPYRIGHTS` in `DESCRIPTION` for the
   bundled BSD-3-Clause Joe-Kuo direction numbers in `src/sobol_jk256.h`.

**Measurements.** On an isolated `-O2` tarball install (R 4.6.2, ACTT-2
`n = 200`, `times = 1:14`, `orm` fit `ordered(y) ~ yprev + rms::rcs(time, 3) +
tx`, 20 seeds, fixed `4096L` single-replicate Correlation-PCA hash-scrambled
Sobol' RQMC):

- `avg_sops(fit, times = 1:14)` (112 active cells):
  - **`med_sec = 0.175 s`** (`max 0.49 s`), `max_sd_se = 3.51e-5` (`med
    1.30e-5`, max `0.24%` of SE), `max_sd_lim = 9.40e-4` (`med 3.73e-4`,
    `p95` `2.33%` / max `2.88%` of `z * SE`).
- `avg_comparisons(fit, variables = list(tx = c(0, 1)), times = 1:14)` (112
  cells):
  - **`med_sec = 0.320 s`** (`max 0.50 s`), `max_sd_se = 2.23e-5` (`med
    6.88e-6`, max `0.98%` of SE), `max_sd_lim = 1.01e-3` (`med 1.65e-4`,
    `p95` `3.01%` / max `3.84%` of `z * SE`).
- `avg_state_time(fit, variables = list(tx = c(0, 1)), times = 1:14)` (16
  cells):
  - **`med_sec = 0.170 s`** (`max 0.44 s`), `max_sd_se = 3.06e-4` (`med
    1.76e-4`, max `0.25%` of SE), `max_sd_lim = 9.62e-3` (`med 4.85e-3`,
    `p95` `2.05%` / max `2.25%` of `z * SE`).
- Single-replicate precision vs multi-replicate split: switching from `4L`
  replicates to `1L` replicate improved SE empirical SD by **2.4x** at fixed
  draw budgets because a single scrambled Sobol' sequence gets full point
  density without splitting into smaller replicates.
- Unified per-profile deduplication & chunked parity (`sops()`, `state_time()`,
  `comparisons()`, `return_draws = FALSE`): exact `0.00e+00` max diff between
  chunked (`mostr.posterior_working_bytes = 2e4`, `mostr.max_sops_draw_cells =
  100`) and unchunked execution across both frequentist MVN (`sop`,
  `time_in_state`, `time_benefit`) and Bayesian `borm` (with and without
  `include_re = TRUE` and `time_map`), and `<= 1.21e-14` compiled-vs-pure-R
  parity across `avg_state_time`, `avg_comparisons`, and `borm`.

**Why.** A single 4,096-point Correlation-PCA Owen-scrambled Sobol' sequence
stabilizes standard errors to `< 1%` of SE (`~3.5e-5` on SOPs) and 95%
percentile limits to `~1e-3` on SOPs (`2–3%` of `z * SE`) in `0.17–0.32 s`,
with predictable runtime, zero convergence warnings, zero tuning options,
higher per-draw accuracy than splitting across 8 replicates, and dramatically
simpler single-pass chunking. Keeping `ci = TRUE` uniformly across all six
prediction functions preserves one consistent API while profile deduplication +
`mostr.posterior_working_bytes` chunking keeps large per-participant calls fast
and memory-bounded.

**Rejected:**
- Adaptive 8-replicate MCSE doubling (`n_draws = "auto"`, `mostr.mvn_mcse_tol`,
  `mostr.mvn_mcse_rel_tol`, `mostr.mvn_max_draws`, `converged`,
  `mostr_warning_mvn_not_converged`): split the draw budget across 8 smaller
  replicates (degrading precision per draw relative to 1 full sequence),
  required extra tuning options, non-convergence warnings, and 2-pass chunk
  re-sync, and ran 2–4x slower (`0.35–0.68 s` even after `z`-scaling percentile
  limits to `16384L`) for minimal accuracy benefit over fixed `4096L`
  single-replicate RQMC.
- Subsampling `borm` posteriors to `100L` by default or introducing string
  sentinels (`n_draws = "all"` / `"auto"`): rejected in favor of a string-free
  `n_draws` contract (`NULL` or whole number) where `borm` uses all stored
  posterior draws by default and users pass an explicit integer when subsampling
  very large posteriors.
- Defaulting per-profile `sops()`, `state_time()`, `comparisons()` to
  `ci = FALSE`: rejected by maintainer in favor of uniform `ci = TRUE` across
  all six prediction functions, paired with per-profile deduplication +
  single-pass `mostr.posterior_working_bytes` chunking when
  `return_draws = FALSE`.
- Letting `mostr.max_sops_draw_cells` cap `return_draws = FALSE` per-profile
  MVN confidence intervals: rejected because draw matrices are not retained
  when `return_draws = FALSE` and profile chunking keeps working memory bounded
  without reducing `n_draws`.
- `fixed_reps = 4L` for fixed integer `n_draws`: degraded SE precision by 2.4x.
- Adding Kuo & Joe to `DESCRIPTION` `Authors@R`: rejected by maintainer;
  `Copyright: file inst/COPYRIGHTS` is the proper attribution for bundled
  BSD-3-Clause direction numbers.

## 2026-12-17: Correlation-PCA Owen-scrambled Sobol' MVN draws, adaptive draw counts, default frequentist CIs, and crossed-draw dropping

**Decided.** Replaced i.i.d. `mvtnorm::rmvnorm()` draws in frequentist MVN
simulation with a self-contained C++ Correlation-PCA Owen-scrambled Sobol'
(RQMC) sampler, added adaptive MCSE draw-count selection (`n_draws = "auto"`),
enabled default conditional-variance MVN CIs (`ci = TRUE`) across all six
prediction functions for frequentist models, and switched frequentist MVN
crossed-threshold handling from aborting on any crossed draw to dropping
crossed draws with a summary warning:

1. **Self-contained C++ Owen-scrambled Sobol' kernel (`src/sobol_rqmc.cpp`,
   `src/sobol_jk256.h`).** Implemented `cpp_sobol_owen_normal()` using Joe-Kuo
   (2008) BSD-3-Clause direction numbers (`new-joe-kuo-6.21201`, dimensions
   2..256), Burley (2020) / Laine-Karras (2011) 32-bit hash-based Owen
   scrambling on both index and coordinate, and R's `Rf_qnorm5()`, supporting
   bit-exact incremental power-of-2 batching (`batch(0, 32) + batch(32, 32) ==
   batch(0, 64)`) and removing the `mvtnorm` import from `DESCRIPTION`. Models
   with `p > 256` use Sobol' for the top 256 principal components and
   `stats::rnorm()` for the tail.
2. **Correlation-scaled PCA factor (`R/mvn_rqmc.R`, `prepare_mvn_pca_plan()`).**
   Constructed `L = diag(sd) %*% U_cor %*% diag(sqrt(lambda_cor))` with
   canonicalized eigenvector signs (largest-magnitude entry made positive) so
   seeded runs are portable across BLAS/LAPACK implementations. In a 40-repeat
   ablation on ACTT-2 `orm` PO (`p = 17`, `D = 1024`, vs 65,536-draw ground
   truth), Correlation-PCA with scrambled replicates delivered **9.2x**
   effective sample size gain on `std.error` (`MaxRMSE_SE = 0.000182` vs
   `0.000553` for i.i.d.) and **1.7x-1.8x** gain on 95% percentile CIs
   (`MaxRMSE_CI = 0.001694` vs `0.002178`; `MedRMSE_CI = 0.000363` vs
   `0.000487`), outperforming raw Covariance-PCA (`3.9x` SE / `1.3x` CI), where
   small raw variances on `rcs(time)` slopes pushed high-leverage parameters
   into tail Sobol' dimensions.
3. **Random scramble keys by default (Option B).** `seed = NULL` draws fresh
   32-bit scramble keys from R's RNG (`sample.int()`), keeping calls unbiased
   and independent across simulation-study replicates while remaining bit-exact
   reproducible under `set.seed()` or explicit `seed = <int>` (which restores
   `.Random.seed` on exit). Added `force(x)` at the entry of `inferences()` and
   `inferences_internal()` before `with_local_seed()` so nested calls such as
   `inferences(avg_sops(fit, ...), seed = 1)` do not evaluate `x` inside the
   inference seed scope.
4. **Adaptive draw-count selection (`n_draws = "auto"`).** Across 8 independent
   scrambled replicates starting at 64 draws/replicate (512 total), draws double
   losslessly up to `mostr.mvn_max_draws = 4096L` (and bounded by
   `mostr.max_sops_draw_cells` for per-profile outputs) until the worst
   replicate MCSE across `std.error`, `conf.low`, and `conf.high` satisfies
   `mcse <= max(mostr.mvn_mcse_tol, mostr.mvn_mcse_rel_tol * std.error)`
   (defaults `5e-4` and `0.02`, registered in `R/mostr-constants.R` and
   documented in `R/mostr-options.R`). In `inferences()`, `n_draws = "auto"`
   resolves to adaptive RQMC for `method = "mvn"` and `1000L` for `"bootstrap"`
   and `"fwb"`.
5. **Default frequentist MVN CIs across all six prediction APIs.** Added
   `ci = TRUE`, `n_draws = "auto"`, `conf_type = "auto"`, and (on
   `comparisons()` and `avg_comparisons()`) `null = "auto"` across `sops()`,
   `avg_sops()`, `state_time()`, `avg_state_time()`, `comparisons()`, and
   `avg_comparisons()`, keeping `return_draws = FALSE` by default. `ci = FALSE`
   skips MVN for frequentist models and errors on `borm` (whose point estimates
   require posterior draws). Internal `*_impl()` and replay helpers compute
   point estimates only; `inferences()` overrides default MVN intervals via
   `clear_inference_results()` (extended to clear `mcse` and `n_crossed_draws`).
6. **Crossed-threshold MVN draw dropping.** Point estimates, `borm` posterior
   draws, and bootstrap refits still abort with `mostr_crossed_thresholds`. In
   frequentist MVN paths (`drop_crossed = TRUE`), crossed draws are masked to
   `NA_real_` and excluded from the interval with a classed warning
   (`mostr_warning_crossed_threshold_draws`) reporting exact count and
   percentage; if fewer than 2 valid draws remain, the call aborts with
   `mostr_crossed_thresholds`.

**Why.** Default MVN intervals make frequentist prediction calls immediately
informative (matching `borm`'s ergonomics while leaving `inferences()` to
override with analytical unconditional variance or refit bootstraps), RQMC +
adaptive MCSE stabilizes reported probabilities to the third decimal place
without over-drawing on larger-scale time/ratio estimands, and dropping crossed
MVN draws avoids fatal failures when a tiny fraction of draws cross in
partial proportional-odds or small-sample fits.

**Rejected:**
- Unscaled Covariance-PCA (`eigen(Sigma)`): delivered only `3.9x` SE / `1.3x`
  CI gain vs `9.2x` / `1.7x-1.8x` for Correlation-PCA because predictor scaling
  dominated eigenvalue ordering.
- Antithetic pairing `(Z, -Z)` on Owen-Sobol': degraded SE gain from `9.2x` to
  `1.3x` in the ablation because squared deviations are even functions.
- Fixed deterministic scramble keys when `seed = NULL` (Option A): rejected
  because fixed finite-`D` tail quantile offsets correlate across simulation
  study replicates (~0.1%-0.2% systematic coverage bias).
- Extra warning caution when >5% of MVN draws cross: explicitly declined by
  maintainer; the single count/percentage warning plus the `< 2` valid draws
  abort is sufficient and cleaner.
- External CRAN QMC dependency (`qrng` / `randtoolbox` / `mvtnorm`): rejected
  to keep zero new dependencies and enable exact incremental doubling inside
  the package's C++ layer.

## 2026-12-17: In-place v1.0 SOP, post-processing, `robcov`, and FWB performance upgrades

**Decided.** Upgraded the existing v1.0 SOP recursion, draw post-processing,
robust covariance, and bootstrap/FWB pipelines in place on
`perf/v1-sops-speedups` (commits `8193e33`, `fa58207`, `69da695`, `758f84c`,
`821e5f2`, `a4f9916`, `24799ed`, merged at `1c08b70`), rather than porting
`dev/mostr`'s parallel fast-path stack:

1. **OpenMP with strict single-threaded default (`mostr.threads = 1L`).**
   Added `src/Makevars` and `src/Makevars.win` (`$(SHLIB_OPENMP_CXXFLAGS)`),
   registered `mostr.threads` (`default = 1L`) in `R/mostr-constants.R` and
   `R/mostr-options.R`, and added `mostr_resolve_threads()` (clamped against
   `OMP_NUM_THREADS` and `OMP_THREAD_LIMIT`, including comma-separated lists
   such as `"4,2"`) and `mostr_with_single_thread()` (applied inside parallel
   bootstrap/FWB R workers to prevent oversubscription). All OpenMP loops are
   `#ifdef _OPENMP`-guarded, make zero R API calls, and parallelize over
   independent draws or summary columns so `1T` and `NT` results are bit-exact
   `identical()`. Native MVN and `borm` multi-draw workloads parallelize
   in-process via OpenMP instead of spawning `future.callr` workers.
2. **Three lean C++ kernels in `src/sops.cpp` plus OpenMP on existing draw
   kernels.** Added `cpp_dedup_profiles()` ($O(N)$ IEEE-754 bit-exact hashing),
   `cpp_summarize_draw_matrix()` (OpenMP over columns, exact R type-7 quantiles,
   two-pass unbiased SD, `Inf`/`-Inf` rules, and `NaN` counts across modes
   0/1/2), and `cpp_run_sop_split_draws()` (unified first-order in-register
   split-design kernel supporting point `D = 1`, MVN, `borm` + `re_offset`, PO
   and NPO/`yde`, optional post-visit-1 starting-state collapse, and direct
   weighted grouped `[D, n_groups, T, K]` output). Added OpenMP across draws to
   `cpp_blrm_probabilities()`, `cpp_logits_to_probs_draws_mt()`,
   `cpp_markov_update_draws()`, `cpp_reduce_sops_draws()`, and
   `cpp_markov_update_second_order_draws()`.
3. **Profile deduplication, post-visit-1 starting-state collapse, and unified
   matrix post-processing.** Added `deduplicate_sop_profiles()` (retrying
   without dedup on crossed thresholds so reported profile counts match
   `nrow(newdata)`), `build_sop_split_plan()` / `run_sop_split_plan()` (via
   `orm_design_with_terms()`, `vglm_design_with_terms()`,
   `borm_design_with_terms()`), and `predict_avg_sops_draws_matrix()` (collapsing
   starting states after visit 1 when not in `group_cols`). Wired
   `avg_state_time()` and `avg_comparisons(sop | time_in_state)` through BLAS
   `dgemm` matrix reduction (`reduce_avg_sops_draw_matrix()`), `time_benefit`
   through deduplicated vectorized chunk reduction (`build_time_benefit_plan()`),
   individual `state_time()`/`comparisons()` through `build_profile_matrix_plan()`,
   and all matrix/draw summaries through `summarize_draw_matrix_native()`.
   Replaced `[.data.frame` row-replication with column-wise `lapply()`/`rep()`
   + `.set_row_names()`, and vectorized `normalize_interpolated_sops()`,
   `trapezoid_auc()`, `time_in_state_tidy_matrix()`, `marginalize_sops_array()`,
   `fast_group_bootstrap()`, and `materialize_bootstrap_sample_indexed()`.
4. **Exact analytical `vglm` observed Hessian and slim `mostm` fits.**
   Implemented the exact cancellation-free analytical tridiagonal observed
   Hessian in `compute_observed_bread_vglm()`
   (`vglm_cumulative_logit_observed_information()`, `jacobian_asymmetry = 0`,
   retaining the unit-scaled FD fallback for non-cumulative-logit or crossed
   fits), reused `X_vlm` across `compute_scores_vglm()` and bread computation,
   eliminated dense `n x M` and `n_mid x P` allocations in
   `compute_scores_orm()`, omitted eager `influence_beta_obs` allocation on
   `mostm` fits (`compute_influence = FALSE` while retaining `$vcov$info$scores`
   and keeping `compute_influence = TRUE` on direct `robcov_vglm()` /
   `robcov_orm_components()` calls), and skipped `markov_rms_model_frame()` on
   coefficient-only `mostm_fit_orm()` refits.
5. **Direct FWB refitting and pre-compiled split-plan reuse.** Added
   `prepare_fwb_refitter()` and `run_fwb_refit()` (`R/bootstrap_helpers.R`) to
   invoke `rms::orm.fit(..., compstats = FALSE)` and
   `VGAM::vglm.fit(..., save.weights = FALSE, qr.arg = FALSE)` (with
   pre-expanded `X.vlm.arg` <= 32 MiB) directly, falling back cleanly to
   `update_bootstrap_model()` whenever unsupported or non-positive weights
   occur. Wired FWB and fixed-`newdata` bootstrap loops (`avg_sops`, `sops`,
   `time_benefit`, individual `state_time`/`comparisons`) to reuse a
   pre-compiled `markov_sop_split_plan` across refits after checking
   `split_plan_compatible_with_refit()` / `refit_split_plan_compatible()`
   against knot shifts and dropped states, and added
   `bootstrap_formula_packages()` and `strip_bootstrap_worker_model()` for
   parallel R workers.
6. **Scope boundaries preserved.** Left analytical `method = "delta"`
   (`cpp_run_sop_delta()`, `build_sop_plan(..., require_budget = TRUE)`)
   untouched for later. Kept `options(mostr.use_r_engine = TRUE)` as the sole
   zero-C++ pure-R verification oracle (with no `mostr.fast_path` switch).

**Why.** In-place upgrades deliver 10x–1,000x speedups on MVN, Bayesian, and
comparison workflows and 49x–157x speedups on `vglm` robust covariance while
keeping one unified code path, zero compiler warnings (`-Wall -Wextra
-pedantic`), bit-exact `1T == 4T` determinism, and numerical parity within
`1.53e-13` on all ORM/`borm` benchmarks (`3.22e-10` on `vglm`, where the exact
analytical Hessian replaces finite differences).

**Rejected:**
- Importing `dev/mostr`'s parallel fast-path stack (`src/sops_fast.cpp`,
  `options(mostr.fast_path = ...)`, and duplicate `*_fast()` wrappers): doubles
  maintenance burden, risks silent divergence between fast and standard paths,
  and weakens `options(mostr.use_r_engine = TRUE)` as the single verification
  oracle.
- Manual 4-wide SIMD unrolling, arm-delta tables, bilinear probing, and custom
  C++ spline/basis evaluators (`NsBasisCtx`, `Rcs*Spec`, `mostr_nonpo`): high
  complexity and maintenance risk for marginal benefit over the clean
  split-design in-register `cpp_run_sop_split_draws()` kernel built directly on
  each engine's design matrices.
- Custom `mostr`/`bmostr` fitting engines: out of scope for v1.0; direct
  `orm.fit()`/`vglm.fit()` FWB refitting and the exact `vglm` observed Hessian
  capture the main fitting/sandwich speedups on top of standard `rms`/`VGAM`.
- Modifying `method = "delta"` (`cpp_run_sop_delta()`) in the same change:
  deferred to isolate scope and preserve exact analytical covariance contracts.
- Defaulting `mostr.threads > 1` or retaining `future.callr` for native MVN
  draw chunks: a `1L` default prevents CPU oversubscription in simulation
  studies that parallelize outer replicates via `future`, while in-process
  OpenMP avoids worker startup and serialization overhead when users request
  multiple threads.

**Measured results (installed `-O2` builds, `benchmarks/local/perf-port/benchmark_port.R`):**
Baseline `0f497fa` vs. upgraded `1c08b70` (`mostr` 0.4.0), installed via
`R CMD INSTALL --no-multiarch --preclean .` with R 4.6.2 (2026-10-29 ucrt) and
Rtools45 GCC 14.3.0 (`g++ -std=gnu++20 -fopenmp -O2 -Wall`, **zero compiler
warnings**) on Windows x86-64 (build 26300, 12 physical / 24 logical cores;
concurrent swarm workers were active during both `before` and `after` runs).
Total suite wall time dropped from **15m39s to 54s (~17.4x overall)**.
Bit-exact threading check on installed `orm_cont_mvn_avg_sops_D200`
(`return_draws = TRUE`, `1T` vs. `4T`): `identical(r1, r4)` is `TRUE` (both
estimates and `attr(..., "draws")`). Worst `MaxAbsDiff` across all 34
benchmarks is `3.216e-10` (from replacing the finite-difference Hessian with
the exact analytical Hessian in `fit_vglm_ppo_robcov`, propagating `2.822e-11`
into `vglm_ppo_mvn_avg_sops_D200_1T`); all ORM and `borm` checks are
`<= 1.528e-13`:

| Benchmark | Before (s) | After (s) | Speedup | MaxAbsDiff |
|---|---:|---:|---:|---:|
| `fit_orm_disc` | 2.3400 | 2.1500 | 1.09x | 8.327e-17 |
| `orm_disc_sops` | 0.2700 | 0.0200 | 13.50x | 4.441e-16 |
| `orm_disc_avg_sops` | 0.2800 | 0.0200 | 14.00x | 4.441e-16 |
| `orm_disc_avg_state_time_rt` | 0.2800 | 0.0300 | 9.33x | 5.329e-15 |
| `orm_disc_avg_comp_sop` | 0.2500 | 0.0300 | 8.33x | 8.882e-16 |
| `orm_disc_avg_comp_tis_rt` | 0.2800 | 0.0500 | 5.60x | 7.105e-15 |
| `orm_disc_avg_comp_tb` | 0.4500 | 0.0100 | 45.00x | 6.328e-15 |
| `orm_disc_mvn_avg_sops_D500_1T` | 48.9500 | 0.0800 | 611.87x | 3.886e-15 |
| `orm_disc_mvn_avg_time_rt_D500_1T` | 70.6800 | 0.0800 | 883.50x | 3.197e-14 |
| `orm_disc_mvn_comp_sop_D500_1T` | 60.6900 | 0.0600 | 1011.50x | 6.439e-15 |
| `orm_disc_mvn_comp_tis_rt_D500_1T` | 59.2300 | 0.0700 | 846.14x | 7.105e-15 |
| `orm_disc_mvn_comp_tb_D500_1T` | 65.1700 | 0.1100 | 592.45x | 6.328e-15 |
| `orm_disc_interpolate_draws_D500` | 0.9400 | 0.5600 | 1.68x | 1.665e-15 |
| `orm_disc_fwb_avg_sops_B15_1T` | 8.7600 | 3.2000 | 2.74x | 5.551e-16 |
| `orm_disc_boot_avg_sops_B15_1T` | 8.7700 | 3.5600 | 2.46x | 4.441e-16 |
| `fit_orm_cont_age` | 0.2800 | 0.2700 | 1.04x | 8.327e-17 |
| `orm_cont_avg_sops` | 0.3600 | 0.0300 | 12.00x | 7.772e-16 |
| `orm_cont_avg_comp_tb` | 0.5300 | 0.0300 | 17.67x | 3.331e-15 |
| `orm_cont_mvn_avg_sops_D200_1T` | 24.6100 | 1.7500 | 14.06x | 1.199e-14 |
| `orm_cont_mvn_avg_sops_D200_4T` | 10.6900 | 0.5000 | 21.38x | 1.199e-14 |
| `orm_cont_mvn_avg_time_D200_1T` | 26.2000 | 1.5900 | 16.48x | 9.415e-14 |
| `orm_cont_mvn_comp_tb_D200_1T` | 28.1300 | 5.3800 | 5.23x | 1.021e-14 |
| `fit_orm_yde_age` | 0.3200 | 0.2600 | 1.23x | 6.939e-17 |
| `orm_yde_avg_sops` | 0.4100 | 0.0300 | 13.67x | 7.772e-16 |
| `orm_yde_mvn_avg_sops_D200_1T` | 27.1700 | 2.4700 | 11.00x | 1.632e-14 |
| `fit_vglm_ppo_robcov` | 5.9700 | 0.8800 | 6.78x | 3.216e-10 |
| `vglm_ppo_avg_sops` | 0.0800 | 0.0200 | 4.00x | 2.220e-16 |
| `vglm_ppo_mvn_avg_sops_D200_1T` | 5.9900 | 0.0200 | 299.50x | 2.822e-11 |
| `vglm_ppo_fwb_avg_sops_B10_1T` | 6.3200 | 6.0500 | 1.04x | 3.331e-16 |
| `borm_po_avg_sops_D200` | 25.6600 | 1.6600 | 15.46x | 9.881e-15 |
| `borm_po_re_avg_sops_D200` | 22.3600 | 1.5800 | 14.15x | 7.772e-15 |
| `borm_po_avg_state_time_D200` | 25.1400 | 1.5700 | 16.01x | 1.528e-13 |
| `borm_po_avg_comp_tb_D200` | 364.1700 | 4.6500 | 78.32x | 1.865e-14 |
| `borm_yde_avg_sops_D200` | 22.7500 | 2.6800 | 8.49x | 5.551e-15 |

Component-level measurements (same machine, R 4.6.2):
- **`robcov_vglm()` & `compute_scores_orm()` (installed builds, ACTT-2 `n = 5,409` rows, `M = 7`, commit `69da695`):**
  `compute_observed_bread_vglm()` PO `10.10 s -> 0.080 s` (126x), PPO `15.70 s -> 0.100 s` (157x), weighted+offset `7.86 s -> 0.080 s` (98x); full `robcov_vglm()` PO `9.34 s -> 0.190 s` (49x), PPO `16.44 s -> 0.205 s` (80x), max diff vs. FD `<= 3.79e-10` (bread `<= 1.70e-10`); `compute_scores_orm()` `10–15 ms -> <= 5 ms` (max rel diff `<= 4.45e-15`; `robcov_orm()` var diff `2.78e-16`).
- **Direct FWB refitter (`prepare_fwb_refitter()` / `run_fwb_refit()`, 15 refits on ACTT-2 `n = 200`, `times = 1:14`, 2,704 rows, pure-R refit comparison vs. `materialize_fwb_bootstrap_sample()` + `update_bootstrap_model()` under `pkgload::load_all()`, commit `758f84c`):**
  `orm` PO `1.130 s -> 0.860 s` (1.31x), `orm` penalized (`penalty = 2`) `1.220 s -> 0.680 s` (1.79x), `orm` `yde` 1-col `1.320 s -> 0.910 s` (1.45x), `vglm` PO `9.920 s -> 7.670 s` (1.29x; `5.420 s -> 4.320 s` with `use_coefstart = TRUE`), `vglm` PPO `11.890 s -> 10.260 s` (1.16x; `7.060 s -> 5.830 s` with `use_coefstart = TRUE`), and `violet` `n = 400`, `times = 1:20` (`parallel = FALSE ~ rcs(time, 3)`) `12.440 s -> 8.140 s` (1.53x from pre-expanded `X.vlm.arg`). Max diff vs. `update_bootstrap_model()` was `0.00e+00` on `coef()`, `model_gamma_matrix()`, and compiled `predict_markov_sops()` across all 19 tested `orm`/`vglm` variants.

## 2026-12-17: Support `rms 8.3` `yde`/`ytrans` in `orm`, replace `blrm` with `rmsb::borm`, and lock explicit refusals

**Decided.** Adopted `rms (>= 8.3-0)` and `rmsb (>= 2.0-0)` features in `mostr` (requiring `R (>= 4.4.0)` to match `rms 8.3`):

1. **Replaced `engine = "blrm"` with `engine = "borm"`.** `R/engine-borm.R` replaces `R/engine-blrm.R`, returning `c("mostm_borm", "mostm")` and using `mostr.borm_chunk_size` / `mostr.borm_avg_chunk_size`. Passing `engine = "blrm"` or a raw `blrm` fit aborts with a migration error pointing to `engine = "borm"`. Posterior `gamma` draw extraction supports `rstan` and `cmdstan`, with an internal forward-compatibility branch for `stanli` (`stanli::as_draws_array()`).
2. **Unified `yde`/`ytrans` partial proportional-odds support for `orm` and `borm`.** Both engines support 1-column `ytrans`, multi-column matrix `ytrans`, and saturated `ytrans = "all"`. No C++ kernel changes were needed: `orm` maps `yde`/`ytrans` onto Track 1's $M \times (1 + p + q)$ effective $\Gamma = [\alpha, \mathbf{1}_M \beta^\top, H\,\mathrm{Tau}^\top]$ (with `.yde::` prefixes preventing column collisions with `X`) and extends `robcov_orm()` (`compute_scores_orm()`, `orm_penalty_gradient()`) and Track 2 MVN draws; `borm` uses `cpp_blrm_probabilities()` for PO and 1-column `ytrans` and `cpp_logits_to_probs_draws()` for multi-column / `"all"` `ytrans`.
3. **Cumulative-logit link only (`family = "logistic"`).** Non-logistic links (`probit`, `loglog`, `cloglog`, `cauchit`) remain explicitly refused for both `orm` and `borm`.
4. **Analytical `method = "delta"` stays PO-only.** `delta_validate_full_po_model()` refuses `orm` `yde` fits consistently with `vglm` PPO fits; partial proportional-odds fits use `method = "mvn"` (default), `"bootstrap"`, or `"fwb"`.
5. **Explicit refusals for unsupported upstream features.** `mostm()` and engine validators explicitly refuse:
   - `Ocens()` censored responses on all engines (discrete-time Markov recursion requires an observed discrete state to roll forward as `yprev`);
   - `orm` random effects (`cluster()` and `mix_re()`) (AGQ fits predict conditional median-participant probabilities at $u = 0$ rather than marginal SOPs, and `robcov_orm()` does not apply);
   - `borm` dual-sigma `mix_re()` (`ormcon.stan` stores unscaled `gamma_raw` under `use_mre == 1` and would require tracking visit-varying random-effect scales across `times`); and
   - `borm(..., method = "optimizing")` (returns a mode list with no `draws` matrix).

**Why.** `rmsb::borm()` strictly supersedes `rmsb::blrm()` for every capability `mostr` supports (PO, 1-column PPO, multi-column and saturated `ytrans = "all"` PPO, and `cluster()` random intercepts) while matching `rms::orm()`'s exact `yde`/`ytrans` user syntax. Because `mostr` is still pre-1.0, replacing `blrm` now avoids carrying duplicate Bayesian code, incompatible `ppo`/`cppo` vs `yde`/`ytrans` syntaxes, and deprecation debt into v1.0. Explicit fast-fail refusals prevent silently wrong SOPs (such as unscaled `gamma_raw` under `mix_re()`, or undefined transitions under `Ocens()`).

**Rejected:**
- Supporting both `engine = "borm"` and `engine = "blrm"` side by side: doubles Bayesian docs, validation guards, and Stan test burden for a pre-1.0 package with two conflicting PPO APIs.
- Supporting non-logistic links in `orm`/`borm`: would duplicate C++ probability/derivative kernels and break unified log-odds interpretation across engines.
- Enabling `borm(..., mix_re())` or PPO analytical `delta` in this change: deferred so `yde`/`ytrans` and `borm` ship cleanly with tight scope and dedicated verification if added later.

## 2026-12-16: Two-track C++ SOP recursion engines and opt-in pure-R universal fallback

**Decided.** Replaced the legacy mixed compiled/R fallback SOP execution architecture with two dedicated C++ tracks and an explicit opt-in pure-R universal fallback:

1. **Track 1 (Chunked Point & Bootstrap/FWB Refit Engine, `R/sops-execution-plan.R`).**
   Retired `R/sops-fast-path.R` (`markov_msm_build()`, `markov_msm_run()`), legacy `plan$version = 1L`, and the fallback notification plumbing (`with_sop_fallback_notification_scope()`, `notify_sop_r_engine_fallback()`, and `mostr_state("sop_fallback_notification")`). Standardized the plan API on `build_sop_plan(..., require_budget = TRUE)`, `run_sop_plan_order1()`, and `run_sop_plan_order2()`, and added chunked/streamed C++ execution (`run_sop_streamed_order1()`, `run_sop_streamed_order2()`) when total prebuilt design bytes exceed `mostr.execution_plan_max_bytes`. Standard `orm` and `vglm` fits never auto-fallback to R; `build_sop_plan(..., require_budget = TRUE)` still enforces `mostr_execution_plan_too_large` for `cpp_run_sop_delta()`.
2. **Track 2 (Unified Multi-Draw C++ Engine, `R/sops-draws-engine.R`, `src/sops.cpp`).**
   Added `predict_markov_sops_draws()` unifying Bayesian `blrm` posterior draws (`sops_blrm()`, `avg_sops_blrm()`, `soprob_markov()`) and all three frequentist MVN callers (`inferences_simulation()`, `comparison_simulation_draws()`, `inferences_avg_comparisons_time_benefit_simulation()`). Draw chunks are sized by `mostr.posterior_working_bytes` (or explicit `draw_chunk_size`, eliminating internal `...` smuggling), use `cpp_blrm_probabilities()` (PO & `blrm` cPPO), `cpp_logits_to_probs_draws()` (general `vglm` PPO), `cpp_markov_update_draws()` + `cpp_reduce_sops_draws()` (Order 1), and `cpp_markov_update_second_order_draws()` (Order 2 for both `blrm` and MVN), parallelize across draw chunks in MVN when `workers > 1 && length(chunks) > 1`, and report crossed thresholds consistently via the chunked crossed-draw accumulator (`R/sops-crossed-thresholds.R`).
3. **Universal Pure-R Fallback (`options(mostr.use_r_engine = TRUE)`, `R/sops-engine.R`).**
   Retired mixed `soprob_markov_r_engine()` in favor of `soprob_markov_pure_r()` (plus `reduce_sops_draw_array_pure_r()`), which invokes zero C++ kernels and is triggered only by `options(mostr.use_r_engine = TRUE)` or custom `mostm` subclasses without compiled SOP support (`model_supports_compiled_sops(model) == FALSE`). Verified parity between compiled C++ (Track 1 compiled/streamed and Track 2 `blrm` + MVN) and pure-R to `1e-12` across the test grid.

**Why.** Automatic fallback to R on large frequentist designs caused unexpected 3x–4x slowdowns and noisy messages; `blrm` second-order recursion ran a slow 4D R loop; and MVN simulation repeated single-draw R loops and data-frame key packing per draw. Unifying multi-draw workloads onto chunked C++ kernels eliminates per-draw R overhead, removes silent auto-fallbacks, and turns `options(mostr.use_r_engine = TRUE)` into a clean zero-C++ verification oracle.

**Rejected:**
- Keeping silent or message-notified automatic fallback to R when `execution_plan_max_bytes` is exceeded: replaced by chunked/streamed C++ Track 1.
- Maintaining separate draw loops for `blrm`, `sops`/`avg_sops` MVN, individual comparison MVN, and time-benefit MVN: unified under `predict_markov_sops_draws()` with per-caller chunk reducers.
- Smuggling internal draw-chunking arguments through `...`: replaced with explicit internal parameters alongside `check_unused_dots(...)` on all public prediction functions.

## 2026-12-16: CRAN v1.0 architecture, export surface, and participant terminology

**Decided.** Locked the CRAN v1.0 public API, model container, and package-wide
terminology on `refactor/v1-architecture`:

1. **Option A1 `mostm` S3 class.** `mostm()` returns a dedicated S3 object with
   class `c("mostm_<engine>", "mostm")` and fixed slots `$fit` (raw underlying
   engine fit), `$engine`, `$settings` (`markov_settings`), `$call`,
   `$vcov = list(robust, model, info)` (all `NULL` for `"blrm"`), and `$data`
   (`$fit`, `$refit`, `$starting_profiles`, `$starting_profile_metadata`,
   `$refit_args`, `$prior_weight_column`). Seven unified S3 methods are exported: `coef.mostm()`,
   `vcov.mostm(object, type = c("robust", "model"))`, `print.mostm()`,
   `summary.mostm()`, `print.summary.mostm()`, `logLik.mostm()`, and
   `formula.mostm()`.
2. **Flat two-step `inferences()` API with `method = "mvn"` default and
   `method = "delta"` kept public.** `inferences()` keeps a flat signature
   supporting `method = c("mvn", "delta", "bootstrap", "fwb")`. `method = "mvn"`
   is the default because it works across every frequentist model (including
   partial proportional-odds and second-order fits), while `method = "delta"`
   (with flat `vcov` and `cluster` arguments) stays publicly available for
   deterministic analytical intervals on supported first-order full
   proportional-odds models.
3. **Trimmed CRAN v1.0 export surface.** Exported symbols are locked to 20
   functions and 7 `mostm` S3 methods (plus 4 help topics: `mostr_options`,
   `actt1_preset`, `actt2_preset`, `violet_preset`). Removed from the package:
   `bootstrap_model_coefs()` and `get_effective_coefs()`. Moved internal
   (unexported): `robcov_vglm()` (and its 4 S3 methods), `get_vcov_robust()`,
   `set_coef()` (and its 6 S3 methods), `time_in_state()`, and all 6
   `vcov.markov_*()` post-delta covariance accessors (internal `delta_vcov()`
   remains for internal analytical checks).
4. **`"participant"` terminology.** Renamed `"patient"`/`"patients"` to
   `"participant"`/`"participants"` across R code, roxygen docs, errors,
   warnings, metadata, vignette, README, and developer docs — including
   `sim_markov(n = )`, `warn_dropped_participants()`, warning class
   `mostr_warning_dropped_participants`, `"participant_cluster_robust"`, and
   `cluster_level = "participant"` (preserving verbatim published article
   titles such as the VIOLET NEJM citation).
5. **`first_followup_time` and `subset` NA warning.** For numeric follow-up
   times, `first_followup_time` defaults to `1` and must match the earliest
   observed follow-up visit time (with `>= 1` follow-up indexing distinct from
   baseline time 0). When a `subset` expression evaluates to `NA` on any row,
   `mostm()` signals a classed warning (`mostr_warning_subset_na`) before
   excluding those rows.
6. **Global tolerance, constant, option, and state registry.** Numeric
   tolerances (`crossed_threshold_tolerance = 1e-10` mirrored with
   `kCrossedTolerance` in `src/sops.cpp`, `matrix_symmetry_tol = 1e-8`,
   `cor_pd_rel_tol = 1e-10`, `vglm_jacobian_asym_tol = 1e-5`,
   `replay_abs_tol = 1e-12`, `replay_rel_tol = 1e-10`,
   `sim_prob_rounding_tol = 1e-12`), validated `mostr.*` options, and scoped
   internal state are centralized in `R/mostr-constants.R` via `mostr_const()`,
   `mostr_option()`, `mostr_state()`, and `with_mostr_state()`.

**Why.** A single `mostm` container removes class-dependent return types
(`orm` vs. `robcov_vglm` vs. `blrm`), gives every engine identical S3 methods
including `vcov(fit, type = c("robust", "model"))`, and avoids leaking
implementation-only helpers into the CRAN v1.0 namespace. `"participant"` is
accurate across clinical and non-clinical longitudinal studies alike.
Centralized tolerances and explicit warnings eliminate silent `NA` subset
drops and scattered magic numbers.

**Rejected:**
- Returning raw engine fits with hidden attributes or exposing `robcov_vglm`
  as a public class: inconsistent `coef()`/`vcov()`/`summary()` behavior across
  engines and brittle attribute forwarding.
- Hiding `method = "delta"` from the public `inferences()` API in v1.0:
  rejected by the maintainer so users keep deterministic analytical intervals
  alongside the `"mvn"` default.
- Making `method = "delta"` the default of `inferences()`: its first-order
  full-PO restriction causes errors on partial-PO and second-order models.
- Exporting `time_in_state()`, `robcov_vglm()`, `get_vcov_robust()`,
  `set_coef()`, `vcov.markov_*()`, `bootstrap_model_coefs()`, or
  `get_effective_coefs()`: redundant with `state_time()`/`avg_state_time()`,
  `vcov.mostm()`, and `inferences()`, or strictly internal plumbing.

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
