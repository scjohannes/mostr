# Refit bootstraps always resample the data stored on a mostm() fit, so the
# public API accepts no separate refit data and the low-level bootstrap helpers
# stay internal.
test_that("the package exposes Markov workflows without removed APIs", {
  # `load_all()` exports every function, so read the declared exports.
  namespace_lines <- readLines(system.file("NAMESPACE", package = "mostr"))
  declared_exports <- sub(
    "^export\\((.*)\\)$",
    "\\1",
    grep("^export\\(", namespace_lines, value = TRUE)
  )
  declared_s3_methods <- sub(
    "^S3method\\(([^,]+),([^)]+)\\)$",
    "\\1.\\2",
    grep("^S3method\\(", namespace_lines, value = TRUE)
  )
  expected_exports <- c(
    "avg_comparisons",
    "avg_sops",
    "avg_state_time",
    "comparisons",
    "get_draws",
    "inferences",
    "interpolate_sops",
    "mostm",
    "plot_comparisons",
    "plot_correlation",
    "plot_lp_difference",
    "plot_sops",
    "plot_time",
    "plot_transitions",
    "plot_variogram",
    "prepare_markov_data",
    "sim_markov",
    "soprob_markov",
    "sops",
    "state_time"
  )
  expected_s3_methods <- c(
    "coef.mostm",
    "formula.mostm",
    "logLik.mostm",
    "print.mostm",
    "print.summary.mostm",
    "summary.mostm",
    "vcov.mostm"
  )
  expect_setequal(declared_exports, expected_exports)
  expect_setequal(declared_s3_methods, expected_s3_methods)

  argument_names <- function(funs) {
    unique(unlist(lapply(funs, function(fun) names(formals(fun)))))
  }

  cases <- list(
    list(
      label = "removed functions",
      names = c(
        "assess_operating_characteristics",
        "format_competing_risks",
        "jackknife_mcse",
        "plot_operchar",
        "recurr_event",
        "run_power_iteration",
        "sample_from_arrow",
        "sim_actt2_brownian",
        "sim_actt2_markov_60day",
        "sim_trajectories_brownian",
        "sim_trajectories_brownian_gap",
        "sim_trajectories_deterministic",
        "sim_trajectories_tte",
        "states_to_drs",
        "states_to_hce",
        "states_to_tte",
        "states_to_tte_v2",
        "states_to_ttest",
        "summarize_oc_results",
        "summarize_power_results",
        "tidy_bootstrap_coefs",
        "orm_markov",
        "vglm_markov",
        "blrm_markov",
        "tidy_po",
        "calc_time_in_state_diff",
        "lp_violet",
        "sim_trajectories_markov",
        "sim_actt1_markov",
        "sim_actt2_markov",
        "sim_violet_markov",
        "bootstrap_model_coefs",
        "get_effective_coefs"
      ),
      within = ls(asNamespace("mostr"), all.names = TRUE),
      present = FALSE
    ),
    list(
      label = "main workflow exports",
      names = c(
        "sim_markov",
        "mostm",
        "sops",
        "avg_sops",
        "state_time",
        "avg_state_time",
        "comparisons",
        "avg_comparisons",
        "inferences",
        "get_draws"
      ),
      within = getNamespaceExports("mostr"),
      present = TRUE
    ),
    list(
      label = "unexported internal helpers",
      names = c(
        "robcov_vglm",
        "get_vcov_robust",
        "set_coef",
        "time_in_state",
        "bootstrap_analysis_wrapper",
        "apply_to_bootstrap",
        "fast_group_bootstrap",
        "materialize_bootstrap_sample_indexed",
        "drop_absent_states"
      ),
      within = declared_exports,
      present = FALSE
    ),
    list(
      label = "separate refit data in SOP functions",
      names = "refit_data",
      within = argument_names(list(sops, avg_sops, avg_comparisons, avg_state_time)),
      present = FALSE
    ),
    list(
      # The fit records the absorbing states and the gap column, and
      # `time_covariates` was replaced by time terms in the formula.
      label = "fit settings and time_covariates in prediction and plot functions",
      names = c("absorb", "gap_var", "time_covariates"),
      within = argument_names(list(
        sops, avg_sops, state_time, avg_state_time, comparisons,
        avg_comparisons, soprob_markov, plot_lp_difference, plot_transitions,
        plot_correlation, plot_variogram
      )),
      present = FALSE
    ),
    list(
      label = "fit settings recorded by mostm()",
      names = c("absorb", "gap_var"),
      within = argument_names(list(mostm)),
      present = TRUE
    ),
    list(
      label = "inference functions in the declared exports",
      names = "inferences",
      within = declared_exports,
      present = TRUE
    )
  )

  for (case in cases) {
    unexpected <- if (case$present) {
      setdiff(case$names, case$within)
    } else {
      intersect(case$names, case$within)
    }
    expect_equal(unexpected, character(), info = case$label)
  }
})
