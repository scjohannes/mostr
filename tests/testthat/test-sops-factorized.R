test_that("cpp_dedup_profiles deduplicates bit-exact keys across atomic types", {
  x_dbl <- c(0.0, -0.0, 1.5, 1.5, NA_real_, NA_real_, 2.0)
  x_int <- c(1L, 1L, 2L, 2L, 3L, 3L, 1L)
  x_chr <- c("a", "a", "b", "b", NA_character_, NA_character_, "a")
  x_lgl <- c(TRUE, TRUE, FALSE, FALSE, NA, NA, TRUE)

  res <- mostr:::cpp_dedup_profiles(list(x_dbl, x_int, x_chr, x_lgl))
  expect_identical(res$first_idx, c(1L, 3L, 5L, 7L))
  expect_identical(res$map, c(1L, 1L, 2L, 2L, 3L, 3L, 4L))
  expect_identical(res$counts, c(2L, 2L, 2L, 1L))
})

test_that("mostr.fast_path option defaults to TRUE and rejects invalid values", {
  withr::local_options(list(mostr.fast_path = NULL))
  expect_true(mostr:::mostr_use_fast_path())

  withr::local_options(list(mostr.fast_path = TRUE))
  expect_true(mostr:::mostr_use_fast_path())

  withr::local_options(list(mostr.fast_path = FALSE))
  expect_false(mostr:::mostr_use_fast_path())

  for (bad in list(NA, "true", 1L, c(TRUE, FALSE))) {
    withr::with_options(list(mostr.fast_path = bad), {
      expect_error(
        mostr:::mostr_use_fast_path(),
        class = "mostr_error",
        regexp = "mostr.fast_path"
      )
    })
  }
})

test_that("mostr_resolve_threads defaults strictly to 1T and respects env caps", {
  withr::local_options(list(mostr.threads = NULL))
  withr::local_envvar(c(OMP_NUM_THREADS = NA, OMP_THREAD_LIMIT = NA))

  expect_identical(mostr:::mostr_resolve_threads(), 1L)
  expect_identical(mostr:::mostr_resolve_threads(use_option = TRUE), 1L)
  expect_identical(mostr:::mostr_resolve_threads(workers = NULL), 1L)
  expect_identical(mostr:::mostr_resolve_threads(workers = 1L), 1L)
  expect_identical(mostr:::mostr_resolve_threads(workers = 4L), 4L)

  withr::with_options(list(mostr.threads = 6L), {
    expect_identical(mostr:::mostr_resolve_threads(use_option = TRUE), 6L)
    expect_identical(mostr:::mostr_resolve_threads(use_option = FALSE), 1L)
    expect_identical(
      mostr:::mostr_with_single_thread(
        mostr:::mostr_resolve_threads(use_option = TRUE)
      ),
      1L
    )
  })

  withr::with_envvar(c(OMP_NUM_THREADS = "3,2", OMP_THREAD_LIMIT = "2"), {
    expect_identical(mostr:::mostr_resolve_threads(workers = 8L), 2L)
    withr::with_options(list(mostr.threads = 8L), {
      expect_identical(mostr:::mostr_resolve_threads(use_option = TRUE), 2L)
    })
  })

  expect_error(
    mostr:::mostr_resolve_threads(workers = 0),
    class = "mostr_error"
  )
  expect_error(
    mostr:::mostr_resolve_threads(workers = NA_real_),
    class = "mostr_error"
  )
})

make_factorized_test_data <- function(n_patients = 140L, times = 1:8, seed = 4101L) {
  traj <- withr::with_seed(
    seed,
    make_markov_trajectories(
      n_patients = n_patients,
      times = times,
      n_states = 4,
      thresholds = c(-1.2, 0.0, 1.2),
      allowed_start_state = 1:3,
      absorb = 4,
      treatment_effect = 0.4,
      seed = seed
    )
  )
  pids <- unique(traj$id)
  withr::with_seed(seed + 1L, {
    pat_cov <- data.frame(
      id = pids,
      age = 55 + stats::rnorm(length(pids), 0, 10),
      grp = factor(sample(c("A", "B"), length(pids), replace = TRUE))
    )
  })
  traj <- merge(traj, pat_cov, by = "id", sort = FALSE)
  traj <- traj[order(traj$id, traj$time), ]
  prepare_markov_data(traj, absorb = 4)
}

expect_fast_ref_equal <- function(fast_obj, ref_obj, tol = 1e-12, info = NULL) {
  df_fast <- as.data.frame(fast_obj)
  df_ref <- as.data.frame(ref_obj)
  expect_identical(names(df_fast), names(df_ref), info = info)
  expect_identical(nrow(df_fast), nrow(df_ref), info = info)
  for (col in names(df_fast)) {
    if (is.numeric(df_fast[[col]])) {
      expect_equal(
        df_fast[[col]],
        df_ref[[col]],
        tolerance = tol,
        info = paste(info, col)
      )
    } else {
      expect_identical(df_fast[[col]], df_ref[[col]], info = paste(info, col))
    }
  }
}

test_that("options(mostr.fast_path = TRUE vs FALSE) matches across point summaries for mostr, orm, and vglm", {
  skip_on_cran() # The pass depends on the seed.
  skip_if_not_installed("rms")
  skip_if_not_installed("VGAM")

  md <- make_factorized_test_data(n_patients = 140L, times = 1:8, seed = 4101L)
  base <- md[md$time == 1, , drop = FALSE]
  ss <- list(low = "1", mid = c("2", "3"), dead = "4")
  tmap <- stats::setNames(as.numeric(1:8) * 2.0, as.character(1:8))

  orm_formulas <- list(
    no_cont_cov = ordered(y) ~ yprev + rms::rcs(time, 3) + tx,
    linear_age = ordered(y) ~ yprev + rms::rcs(time, 3) + tx + age,
    rcs_age = ordered(y) ~ yprev + rms::rcs(time, 3) + tx + rms::rcs(age, 3),
    interact_age = ordered(y) ~ yprev + rms::rcs(time, 3) * age + tx,
    interact_yprev = ordered(y) ~ yprev + rms::rcs(time, 3) + tx + age * yprev
  )

  fits <- lapply(orm_formulas, function(fml) {
    suppressWarnings(mostm(fml, data = md, engine = "orm", id_var = "id", absorb = "4"))
  })
  fits$mostr_ns <- suppressWarnings(mostm(
    ordered(y) ~ yprev + splines::ns(time, 3) * age + tx,
    data = md,
    engine = "mostr",
    id_var = "id",
    absorb = "4"
  ))
  fits$vglm_po <- suppressWarnings(mostm(
    ordered(y) ~ yprev + rms::rcs(time, 3) + tx + age,
    data = md,
    engine = "vglm",
    id_var = "id",
    absorb = "4"
  ))
  fits$vglm_ns <- suppressWarnings(mostm(
    ordered(y) ~ yprev + splines::ns(time, df = 3) + tx + splines::ns(age, df = 3),
    data = md,
    engine = "vglm",
    id_var = "id",
    absorb = "4"
  ))
  fits$vglm_ppo <- suppressWarnings(mostm(
    ordered(y) ~ yprev + rms::rcs(time, 3) + tx + age,
    data = md,
    engine = "vglm",
    family = VGAM::cumulative(parallel = FALSE ~ tx, reverse = TRUE),
    id_var = "id",
    absorb = "4"
  ))

  for (nm in names(fits)) {
    fit <- fits[[nm]]
    run_all <- function() {
      list(
        sops = sops(fit, newdata = base[1:12, ], times = 1:8),
        avg_sops = avg_sops(fit, variables = list(tx = c(0, 1)), times = 1:8),
        avg_sops_by = avg_sops(fit, variables = list(tx = c(0, 1)), by = "grp", times = 1:8),
        state_time = state_time(fit, newdata = base[1:12, ], state_sets = ss, times = 1:8),
        avg_state_time = avg_state_time(
          fit,
          variables = list(tx = c(0, 1)),
          state_sets = ss,
          by = "grp",
          times = 1:8,
          time_map = tmap,
          baseline_time = 0
        ),
        cmp_ind_sop = comparisons(
          fit,
          newdata = base[1:12, ],
          variables = list(tx = c(0, 1)),
          estimand = "sop",
          state_sets = ss,
          times = 1:8
        ),
        cmp_avg_sop_ratio = avg_comparisons(
          fit,
          variables = list(tx = c(0, 1)),
          estimand = "sop",
          state_sets = ss,
          comparison = "ratio",
          by = "grp",
          times = 1:8
        ),
        cmp_avg_tis = avg_comparisons(
          fit,
          variables = list(tx = c(0, 1)),
          estimand = "time_in_state",
          state_sets = ss,
          by = "grp",
          times = 1:8,
          time_map = tmap,
          baseline_time = 0
        ),
        cmp_avg_tb = avg_comparisons(
          fit,
          variables = list(tx = c(0, 1)),
          estimand = "time_benefit",
          by = "grp",
          times = 1:8
        ),
        cmp_avg_tb_rt = avg_comparisons(
          fit,
          variables = list(tx = c(0, 1)),
          estimand = "time_benefit",
          by = "grp",
          times = 1:8,
          time_map = tmap,
          baseline_time = 0
        )
      )
    }

    res_fast <- withr::with_options(list(mostr.fast_path = TRUE), run_all())
    res_ref <- withr::with_options(list(mostr.fast_path = FALSE), run_all())
    for (k in names(res_fast)) {
      expect_fast_ref_equal(res_fast[[k]], res_ref[[k]], tol = 1e-12, info = paste(nm, k))
    }
  }
})

test_that("inferences(method = 'mvn') matches fast_path = TRUE vs FALSE and workers = 1 vs 4 for mostr, orm, and vglm", {
  skip_on_cran() # The pass depends on the seed.
  skip_if_not_installed("rms")
  skip_if_not_installed("VGAM")

  md <- make_factorized_test_data(n_patients = 140L, times = 1:6, seed = 4202L)
  base <- md[md$time == 1, , drop = FALSE]
  # Include duplicated profiles to test deduplicated individual MVN paths.
  sub_profiles <- base[c(1, 2, 1, 3, 2, 4), , drop = FALSE]
  ss <- list(low = "1", mid = c("2", "3"), dead = "4")
  tmap <- stats::setNames(as.numeric(1:6) * 2.0, as.character(1:6))

  fits <- list(
    mostr_ns = suppressWarnings(mostm(
      ordered(y) ~ yprev + splines::ns(time, 3) + tx + age,
      data = md,
      engine = "mostr",
      id_var = "id",
      absorb = "4"
    )),
    orm = suppressWarnings(mostm(
      ordered(y) ~ yprev + rms::rcs(time, 3) + tx,
      data = md,
      engine = "orm",
      id_var = "id",
      absorb = "4"
    )),
    orm_cov = suppressWarnings(mostm(
      ordered(y) ~ yprev + rms::rcs(time, 3) + tx + age,
      data = md,
      engine = "orm",
      id_var = "id",
      absorb = "4"
    )),
    vglm_po = suppressWarnings(mostm(
      ordered(y) ~ yprev + rms::rcs(time, 3) + tx,
      data = md,
      engine = "vglm",
      id_var = "id",
      absorb = "4"
    )),
    vglm_ppo = suppressWarnings(mostm(
      ordered(y) ~ yprev + rms::rcs(time, 3) + tx,
      data = md,
      engine = "vglm",
      family = VGAM::cumulative(parallel = FALSE ~ tx, reverse = TRUE),
      id_var = "id",
      absorb = "4"
    ))
  )

  for (nm in names(fits)) {
    fit <- fits[[nm]]
    objs <- list(
      avg_sops = avg_sops(fit, variables = list(tx = c(0, 1)), times = 1:6),
      avg_sops_by = avg_sops(fit, variables = list(tx = c(0, 1)), by = "grp", times = 1:6),
      sops_ind = sops(fit, newdata = sub_profiles, times = 1:6),
      avg_st = avg_state_time(
        fit,
        variables = list(tx = c(0, 1)),
        state_sets = ss,
        by = "grp",
        times = 1:6,
        time_map = tmap,
        baseline_time = 0
      ),
      avg_st_visit = avg_state_time(
        fit,
        variables = list(tx = c(0, 1)),
        state_sets = ss,
        times = 1:6,
        time_unit = "days"
      ),
      avg_st_rt_tgt = avg_state_time(
        fit,
        variables = list(tx = c(0, 1)),
        state_sets = ss,
        times = 1:6,
        time_map = tmap,
        baseline_time = 0,
        target_times = c(2, 6, 12)
      ),
      avg_st_set_yprev = avg_state_time(
        fit,
        variables = list(yprev = c("1", "2")),
        state_sets = ss,
        times = 1:6,
        time_map = tmap,
        baseline_time = 0
      ),
      st_ind = state_time(fit, newdata = sub_profiles, state_sets = ss, times = 1:6),
      cmp_sop_diff = avg_comparisons(
        fit,
        variables = list(tx = c(0, 1)),
        estimand = "sop",
        state_sets = ss,
        comparison = "difference",
        times = 1:6
      ),
      cmp_sop_diff_by = avg_comparisons(
        fit,
        variables = list(tx = c(0, 1)),
        estimand = "sop",
        state_sets = ss,
        comparison = "difference",
        by = "grp",
        times = 1:6
      ),
      cmp_sop_ratio = avg_comparisons(
        fit,
        variables = list(tx = c(0, 1)),
        estimand = "sop",
        state_sets = ss,
        comparison = "ratio",
        times = 1:6
      ),
      cmp_sop_ratio_by = avg_comparisons(
        fit,
        variables = list(tx = c(0, 1)),
        estimand = "sop",
        state_sets = ss,
        comparison = "ratio",
        by = "grp",
        times = 1:6
      ),
      cmp_tis = avg_comparisons(
        fit,
        variables = list(tx = c(0, 1)),
        estimand = "time_in_state",
        state_sets = ss,
        by = "grp",
        times = 1:6
      ),
      cmp_tis_ratio = avg_comparisons(
        fit,
        variables = list(tx = c(0, 1)),
        estimand = "time_in_state",
        state_sets = ss,
        comparison = "ratio",
        times = 1:6
      ),
      cmp_tis_ratio_by = avg_comparisons(
        fit,
        variables = list(tx = c(0, 1)),
        estimand = "time_in_state",
        state_sets = ss,
        comparison = "ratio",
        by = "grp",
        times = 1:6
      ),
      cmp_tis_rt_tgt = avg_comparisons(
        fit,
        variables = list(tx = c(0, 1)),
        estimand = "time_in_state",
        state_sets = ss,
        comparison = "difference",
        by = "grp",
        times = 1:6,
        time_map = tmap,
        baseline_time = 0,
        target_times = c(2, 6, 12),
        time_unit = "days"
      ),
      cmp_tb = avg_comparisons(
        fit,
        variables = list(tx = c(0, 1)),
        estimand = "time_benefit",
        by = "grp",
        times = 1:6
      ),
      cmp_tb_rt = avg_comparisons(
        fit,
        variables = list(tx = c(0, 1)),
        estimand = "time_benefit",
        times = 1:6,
        time_map = tmap,
        baseline_time = 0
      ),
      cmp_ind = comparisons(
        fit,
        newdata = sub_profiles,
        variables = list(tx = c(0, 1)),
        estimand = "time_in_state",
        state_sets = ss,
        times = 1:6
      ),
      cmp_ind_tb = comparisons(
        fit,
        newdata = sub_profiles,
        variables = list(tx = c(0, 1)),
        estimand = "time_benefit",
        times = 1:6
      )
    )

    for (onm in names(objs)) {
      obj <- objs[[onm]]
      ct <- if (onm %in% c("avg_sops_by", "avg_st_visit", "cmp_sop_diff_by", "cmp_tis_rt_tgt")) {
        "wald"
      } else {
        "perc"
      }
      r_fast <- withr::with_options(
        list(mostr.fast_path = TRUE),
        inferences(
          obj,
          method = "mvn",
          n_draws = 30L,
          workers = 1L,
          conf_type = ct,
          seed = 77L,
          return_draws = TRUE
        )
      )
      r_ref <- withr::with_options(
        list(mostr.fast_path = FALSE),
        inferences(
          obj,
          method = "mvn",
          n_draws = 30L,
          workers = 1L,
          conf_type = ct,
          seed = 77L,
          return_draws = TRUE
        )
      )
      expect_fast_ref_equal(r_fast, r_ref, tol = 1e-12, info = paste(nm, onm, "fast vs ref"))

      # Verify get_draws() parity on matrix-reduced MVN paths.
      if (onm %in% c(
        "avg_st", "avg_st_visit", "avg_st_rt_tgt", "avg_st_set_yprev",
        "cmp_sop_diff", "cmp_sop_diff_by", "cmp_sop_ratio", "cmp_sop_ratio_by",
        "cmp_tis", "cmp_tis_ratio", "cmp_tis_ratio_by", "cmp_tis_rt_tgt"
      )) {
        d_fast <- get_draws(r_fast)
        d_ref <- get_draws(r_ref)
        expect_true(setequal(names(d_fast), names(d_ref)), info = paste(nm, onm, "draw cols"))
        expect_identical(nrow(d_fast), nrow(d_ref), info = paste(nm, onm, "draw nrow"))
        sort_cols <- setdiff(names(d_fast), c("draw", "estimate", "conf.low", "conf.high", "std.error", "statistic", "p.value", "s.value"))
        ord_f <- do.call(order, lapply(d_fast[sort_cols], as.character))
        ord_r <- do.call(order, lapply(d_ref[sort_cols], as.character))
        expect_equal(
          d_fast$draw[ord_f],
          d_ref$draw[ord_r],
          tolerance = 1e-12,
          info = paste(nm, onm, "get_draws parity")
        )
      }

      # Bit-exactness between 1T and 4T OpenMP execution.
      if (onm %in% c(
        "avg_sops", "sops_ind", "avg_st", "avg_st_rt_tgt",
        "cmp_sop_diff_by", "cmp_sop_ratio", "cmp_tis", "cmp_tis_rt_tgt", "cmp_tb"
      )) {
        r_4t <- withr::with_options(
          list(mostr.fast_path = TRUE),
          inferences(
            obj,
            method = "mvn",
            n_draws = 30L,
            workers = 4L,
            conf_type = ct,
            seed = 77L,
            return_draws = TRUE
          )
        )
        expect_identical(
          as.data.frame(r_fast),
          as.data.frame(r_4t),
          info = paste(nm, onm, "1T vs 4T")
        )
        expect_identical(
          get_draws(r_fast),
          get_draws(r_4t),
          info = paste(nm, onm, "draws 1T vs 4T")
        )
      }
    }
  }
})

test_that("vglm partial PO crossed-threshold MVN error matches between fast_path = TRUE and FALSE", {
  skip_on_cran() # The pass depends on the seed.
  skip_if_not_installed("VGAM")

  md <- make_factorized_test_data(n_patients = 140L, times = 1:5, seed = 4303L)
  fit_ppo <- suppressWarnings(mostm(
    ordered(y) ~ yprev + time + tx,
    data = md,
    engine = "vglm",
    family = VGAM::cumulative(parallel = FALSE ~ tx, reverse = TRUE),
    id_var = "id",
    absorb = "4"
  ))
  # Inflated vcov forces threshold crossing in partial PO draws.
  huge_vcov <- diag(25, length(get_coef(fit_ppo)))
  dimnames(huge_vcov) <- list(names(get_coef(fit_ppo)), names(get_coef(fit_ppo)))

  obj_sops <- avg_sops(fit_ppo, variables = list(tx = c(0, 1)), times = 1:5)
  obj_st <- avg_state_time(fit_ppo, variables = list(tx = c(0, 1)), times = 1:5)
  obj_cmp_sop <- avg_comparisons(
    fit_ppo,
    variables = list(tx = c(0, 1)),
    estimand = "sop",
    times = 1:5
  )
  obj_cmp_tis <- avg_comparisons(
    fit_ppo,
    variables = list(tx = c(0, 1)),
    estimand = "time_in_state",
    times = 1:5
  )
  obj_tb <- avg_comparisons(
    fit_ppo,
    variables = list(tx = c(0, 1)),
    estimand = "time_benefit",
    times = 1:5
  )

  for (obj in list(obj_sops, obj_st, obj_cmp_sop, obj_cmp_tis, obj_tb)) {
    err_fast <- tryCatch(
      withr::with_options(
        list(mostr.fast_path = TRUE),
        inferences(obj, method = "mvn", n_draws = 20L, vcov = huge_vcov, seed = 99L)
      ),
      error = identity
    )
    err_ref <- tryCatch(
      withr::with_options(
        list(mostr.fast_path = FALSE),
        inferences(obj, method = "mvn", n_draws = 20L, vcov = huge_vcov, seed = 99L)
      ),
      error = identity
    )
    expect_s3_class(err_fast, "mostr_crossed_thresholds")
    expect_s3_class(err_ref, "mostr_crossed_thresholds")
    expect_identical(conditionMessage(err_fast), conditionMessage(err_ref))
  }
})

test_that("inferences(method = 'bootstrap' | 'fwb') matches fast_path = TRUE vs FALSE for mostr, orm, and vglm", {
  skip_on_cran() # The pass depends on the seed.
  skip_if_not_installed("rms")
  skip_if_not_installed("VGAM")

  md <- make_factorized_test_data(n_patients = 140L, times = 1:6, seed = 4404L)
  ss <- list(low = "1", mid = c("2", "3"), dead = "4")

  fits <- list(
    mostr = suppressWarnings(mostm(
      ordered(y) ~ yprev + splines::ns(time, 3) + tx + age,
      data = md,
      engine = "mostr",
      id_var = "id",
      absorb = "4"
    )),
    orm = suppressWarnings(mostm(
      ordered(y) ~ yprev + rms::rcs(time, 3) + tx + age,
      data = md,
      engine = "orm",
      id_var = "id",
      absorb = "4"
    )),
    vglm_ppo = suppressWarnings(mostm(
      ordered(y) ~ yprev + rms::rcs(time, 3) + tx,
      data = md,
      engine = "vglm",
      family = VGAM::cumulative(parallel = FALSE ~ tx, reverse = TRUE),
      id_var = "id",
      absorb = "4"
    ))
  )

  for (nm in names(fits)) {
    fit <- fits[[nm]]
    objs <- list(
      avg_sops_by = avg_sops(fit, variables = list(tx = c(0, 1)), by = "grp", times = 1:6),
      avg_st = avg_state_time(fit, variables = list(tx = c(0, 1)), state_sets = ss, times = 1:6),
      cmp_tis = avg_comparisons(
        fit,
        variables = list(tx = c(0, 1)),
        estimand = "time_in_state",
        state_sets = ss,
        times = 1:6
      ),
      cmp_tb = avg_comparisons(
        fit,
        variables = list(tx = c(0, 1)),
        estimand = "time_benefit",
        by = "grp",
        times = 1:6
      )
    )

    for (onm in names(objs)) {
      for (meth in c("bootstrap", "fwb")) {
        r_fast <- withr::with_options(
          list(mostr.fast_path = TRUE),
          suppressWarnings(inferences(
            objs[[onm]],
            method = meth,
            n_draws = 6L,
            workers = 1L,
            seed = 31L,
            return_draws = TRUE
          ))
        )
        r_ref <- withr::with_options(
          list(mostr.fast_path = FALSE),
          suppressWarnings(inferences(
            objs[[onm]],
            method = meth,
            n_draws = 6L,
            workers = 1L,
            seed = 31L,
            return_draws = TRUE
          ))
        )
        tol_b <- if (nm == "mostr") 1e-9 else 1e-12
        expect_fast_ref_equal(
          r_fast,
          r_ref,
          tol = tol_b,
          info = paste(nm, onm, meth)
        )
      }
    }

    # Individual sops() FWB parity
    s_ind <- sops(fit, newdata = md[md$time == 1, ][1:6, ], times = 1:6)
    s_fast <- withr::with_options(
      list(mostr.fast_path = TRUE),
      suppressWarnings(inferences(s_ind, method = "fwb", n_draws = 6L, workers = 1L, seed = 31L))
    )
    s_ref <- withr::with_options(
      list(mostr.fast_path = FALSE),
      suppressWarnings(inferences(s_ind, method = "fwb", n_draws = 6L, workers = 1L, seed = 31L))
    )
    expect_fast_ref_equal(
      s_fast,
      s_ref,
      tol = if (nm == "mostr") 1e-9 else 1e-12,
      info = paste(nm, "sops_fwb")
    )
  }
})

test_that("options(mostr.threads = 4) vs 1 is bit-exact on compiled draw reductions", {
  skip_on_cran() # The pass depends on the seed.

  withr::with_seed(55L, {
    draw_mat <- matrix(stats::rnorm(200L * 128L), nrow = 200L, ncol = 128L)
    pt <- colMeans(draw_mat)
  })
  r1 <- withr::with_options(
    list(mostr.threads = 1L),
    mostr:::summarize_sop_draw_matrix(draw_mat, 0.95, "perc", pt)
  )
  r4 <- withr::with_options(
    list(mostr.threads = 4L),
    mostr:::summarize_sop_draw_matrix(draw_mat, 0.95, "perc", pt)
  )
  expect_identical(r1, r4)

  w1 <- withr::with_options(
    list(mostr.threads = 1L),
    mostr:::summarize_sop_draw_matrix(draw_mat, 0.95, "wald", pt)
  )
  w4 <- withr::with_options(
    list(mostr.threads = 4L),
    mostr:::summarize_sop_draw_matrix(draw_mat, 0.95, "wald", pt)
  )
  expect_identical(w1, w4)
})

test_that("parallel future::multisession simulations run cleanly with workers = 1", {
  skip_on_cran() # Spawns multisession workers.
  skip_if_not_installed("rms")
  skip_if_not_installed("future")
  if (
    requireNamespace("pkgload", quietly = TRUE) &&
      pkgload::is_dev_package("mostr")
  ) {
    skip("Multisession worker test requires an installed package.")
  }

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::multisession, workers = 2L)

  futs <- lapply(c(101L, 202L), function(s) {
    force(s)
    future::future(
      {
        traj <- mostr::sim_markov("actt2", n_patients = 120L, times = 1:6, seed = s)
        md <- mostr::prepare_markov_data(traj, absorb = 8)
        fit <- suppressWarnings(mostr::mostm(
          ordered(y) ~ yprev + splines::ns(time, 3) + tx,
          data = md,
          id_var = "id",
          absorb = "8"
        ))
        cmp <- mostr::avg_comparisons(
          fit,
          variables = list(tx = c(0, 1)),
          estimand = "time_benefit",
          times = 1:6
        )
        inf_mvn <- mostr::inferences(cmp, method = "mvn", n_draws = 50L, workers = 1L, seed = s)
        inf_fwb <- mostr::inferences(cmp, method = "fwb", n_draws = 4L, workers = 1L, seed = s)
        list(
          est = inf_mvn$estimate,
          se_mvn = inf_mvn$std.error,
          se_fwb = inf_fwb$std.error
        )
      },
      seed = TRUE
    )
  })
  res_list <- lapply(futs, future::value)

  expect_length(res_list, 2L)
  expect_true(all(vapply(
    res_list,
    function(x) is.finite(x$est) && is.finite(x$se_mvn) && is.finite(x$se_fwb),
    logical(1)
  )))
})
