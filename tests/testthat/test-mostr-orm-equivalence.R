# Equivalence checks comparing the native `"mostr"` engine against pure
# `engine = "orm"` (`rms::orm()`). Guarded with `skip_if_not_installed("rms")`
# because `rms` is in `Suggests`.

test_that("mostr and pure orm engines agree to machine precision on point estimates, vcov, and SOPs (and mostr refuses delta)", {
  skip_on_cran() # Fits orm and runs two delta inferences (> 0.8s); mostr & orm grid checks run on CRAN.
  skip_if_not_installed("rms")

  md <- grid_cell_data(grid_cell("mostr"))
  fml <- ordered(y) ~ yprev + time + tx + age

  fit_m <- mostm(fml, data = md, engine = "mostr", id_var = "id", absorb = "4")
  fit_o <- mostm(fml, data = md, engine = "orm", id_var = "id", absorb = "4")

  expect_s3_class(fit_m, "mostr_fit")
  expect_s3_class(fit_o, "orm")

  expect_equal(unname(stats::coef(fit_m)), unname(stats::coef(fit_o)), tolerance = 1e-10)
  expect_equal(as.numeric(stats::logLik(fit_m)), as.numeric(stats::logLik(fit_o)), tolerance = 1e-10)
  expect_equal(unname(stats::vcov(fit_m)), unname(get_vcov_robust(fit_o)), tolerance = 1e-10)

  s_m <- avg_sops(fit_m, variables = list(tx = c(0, 1)), times = 1:4)
  s_o <- avg_sops(fit_o, variables = list(tx = c(0, 1)), times = 1:4)
  expect_equal(s_m$estimate, s_o$estimate, tolerance = 1e-10)

  for (vc in c("conditional", "unconditional")) {
    expect_error(
      inferences(s_m, method = "delta", vcov = vc),
      class = "mostr_delta_unsupported_engine"
    )
    d_o <- inferences(s_o, method = "delta", vcov = vc)
    expect_true(all(is.finite(d_o$std.error) & d_o$std.error >= 0))
  }
})

test_that("mostr matches pure orm across weights, subset, scale, penalty, HC1/cadjust, rcs(), p2_var, gap_var, and factor time", {
  skip_on_cran() # The pass depends on the seed.
  skip_if_not_installed("rms")
  skip_if_not_installed("Hmisc")

  traj <- sim_markov("actt2", n_patients = 150, times = 1:10, seed = 701)
  md <- prepare_markov_data(traj, absorb = 8)
  pids <- unique(md$id)
  withr::with_seed(702, {
    md$age <- stats::rnorm(length(pids), 60, 10)[match(md$id, pids)]
    md$pw <- stats::rexp(nrow(md), 1)
    md$pw[sample.int(nrow(md), 25L)] <- 0
  })

  # 1. rcs() + weights + normwt + scale + HC1/cadjust + subset (unpenalized)
  fit_m1 <- mostm(
    ordered(y) ~ yprev + rms::rcs(time, 4) + tx + rms::rcs(age, 4),
    data = md,
    engine = "mostr",
    id_var = "id",
    absorb = "8",
    subset = time <= 9,
    weights = pw,
    normwt = TRUE,
    scale = TRUE,
    type = "HC1",
    cadjust = TRUE
  )
  fit_o1 <- mostm(
    ordered(y) ~ yprev + rms::rcs(time, 4) + tx + rms::rcs(age, 4),
    data = md,
    engine = "orm",
    id_var = "id",
    absorb = "8",
    subset = time <= 9,
    weights = pw,
    normwt = TRUE,
    scale = TRUE,
    type = "HC1",
    cadjust = TRUE
  )
  expect_equal(unname(stats::coef(fit_m1)), unname(stats::coef(fit_o1)), tolerance = 1e-8)
  expect_equal(unname(stats::vcov(fit_m1)), unname(get_vcov_robust(fit_o1)), tolerance = 1e-8)

  # 1b. Explicit penalty.matrix matches rms::orm.fit() to machine precision
  pm <- diag(2.5, ncol(fit_m1$x))
  fit_mp <- mostm(
    ordered(y) ~ yprev + rms::rcs(time, 4) + tx + rms::rcs(age, 4),
    data = md,
    engine = "mostr",
    id_var = "id",
    absorb = "8",
    subset = time <= 9,
    penalty.matrix = pm
  )
  ref_op <- rms::orm.fit(x = fit_mp$x, y = fit_mp$y, penalty.matrix = pm, compstats = FALSE)
  expect_equal(unname(stats::coef(fit_mp)), unname(stats::coef(ref_op)), tolerance = 1e-10)

  # 2. Second-order (p2_var), gap_var, factor time, numeric yprev
  for (cell_args in list(
    list(order = 2L),
    list(visit = "gap"),
    list(time = "factor"),
    list(previous = "numeric")
  )) {
    c_m <- do.call(grid_cell, c(list(engine = "mostr"), cell_args))
    c_o <- do.call(grid_cell, c(list(engine = "orm"), cell_args))
    fm <- grid_fit(c_m)
    fo <- grid_fit(c_o)
    expect_equal(unname(stats::coef(fm)), unname(stats::coef(fo)), tolerance = 1e-9)
    expect_equal(unname(stats::vcov(fm)), unname(get_vcov_robust(fo)), tolerance = 1e-9)
    sm <- avg_sops(fm, variables = list(tx = c(0, 1)), times = grid_times(c_m))
    so <- avg_sops(fo, variables = list(tx = c(0, 1)), times = grid_times(c_o))
    expect_equal(sm$estimate, so$estimate, tolerance = 1e-9)
  }
})

test_that("mostr matches pure orm on mvn, fwb, bootstrap, and bootstrap_model_coefs including dropped levels", {
  skip_on_cran() # The pass depends on the seed.
  skip_if_not_installed("rms")
  skip_if_not_installed("Hmisc")

  traj <- sim_markov("actt2", n_patients = 120, times = 1:8, seed = 703)
  md <- prepare_markov_data(traj, absorb = 8)
  md$yprev_num <- as.numeric(md$yprev)
  pids <- unique(md$id)
  withr::with_seed(704, {
    md$age <- stats::rnorm(length(pids), 55, 10)[match(md$id, pids)]
  })

  fml <- ordered(y) ~ yprev_num + rms::rcs(time, 4) + tx * rms::rcs(age, 4)
  fit_m <- mostm(fml, data = md, engine = "mostr", id_var = "id", absorb = "8")
  fit_o <- mostm(fml, data = md, engine = "orm", id_var = "id", absorb = "8")

  s_m <- avg_sops(fit_m, variables = list(tx = c(0, 1)), times = 1:8)
  s_o <- avg_sops(fit_o, variables = list(tx = c(0, 1)), times = 1:8)

  for (meth in c("mvn", "fwb", "bootstrap")) {
    im <- inferences(s_m, method = meth, n_draws = 6L, seed = 51L, workers = 1L)
    io <- inferences(s_o, method = meth, n_draws = 6L, seed = 51L, workers = 1L)
    expect_equal(im$estimate, io$estimate, tolerance = 1e-9, info = meth)
    expect_equal(im$std.error, io$std.error, tolerance = 1e-7, info = meth)
    expect_equal(im$conf.low, io$conf.low, tolerance = 1e-7, info = meth)
    expect_equal(im$conf.high, io$conf.high, tolerance = 1e-7, info = meth)
  }

  # Fast MVN equivalence on time_benefit (1T and 4T)
  tb_m <- avg_comparisons(fit_m, variables = list(tx = c(0, 1)), estimand = "time_benefit", times = 1:8)
  tb_o <- avg_comparisons(fit_o, variables = list(tx = c(0, 1)), estimand = "time_benefit", times = 1:8)
  tm1 <- inferences(tb_m, method = "mvn", n_draws = 20L, seed = 61L, workers = 1L)
  tm4 <- inferences(tb_m, method = "mvn", n_draws = 20L, seed = 61L, workers = 4L)
  to1 <- inferences(tb_o, method = "mvn", n_draws = 20L, seed = 61L, workers = 1L)
  expect_identical(as.data.frame(tm1), as.data.frame(tm4))
  expect_equal(tm1$estimate, to1$estimate, tolerance = 1e-9)
  expect_equal(tm1$std.error, to1$std.error, tolerance = 1e-7)
  expect_equal(tm1$conf.low, to1$conf.low, tolerance = 1e-7)
  expect_equal(tm1$conf.high, to1$conf.high, tolerance = 1e-7)

  # Dropped covariate factor level: `mostr` drops the unused level cleanly
  # (marking `siteS3` NA while keeping `tx`), whereas `rms::orm` fails on the
  # dropped draw; on all draws where `site = "S3"` is present, both match.
  md_site <- md
  site_map <- rep("S1", length(pids))
  site_map[seq_len(60L)] <- "S2"
  site_map[1L] <- "S3"
  md_site$site <- factor(site_map[match(md_site$id, pids)])
  fm_s <- mostm(ordered(y) ~ yprev_num + time + tx + site, data = md_site, engine = "mostr", id_var = "id", absorb = "8")
  fo_s <- mostm(ordered(y) ~ yprev_num + time + tx + site, data = md_site, engine = "orm", id_var = "id", absorb = "8")

  bm <- suppressWarnings(withr::with_seed(55L, bootstrap_model_coefs(fm_s, n_draws = 12L, workers = 1L)))
  bo <- suppressWarnings(withr::with_seed(55L, bootstrap_model_coefs(fo_s, n_draws = 12L, workers = 1L)))
  expect_identical(is.na(bm$siteS3), is.na(bo$tx))
  expect_lt(sum(!is.na(bm$siteS3)), 12L)
  keep <- !is.na(bo$tx)
  expect_equal(bm$tx[keep], bo$tx[keep], tolerance = 1e-8)
})
