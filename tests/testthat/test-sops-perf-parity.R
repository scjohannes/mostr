# Parity, threading, and regression tests for the compiled SOP engines,
# OpenMP draw kernels, matrix reducers, analytical vglm bread, and direct
# FWB refitting.
#
# Every compiled path is checked directly against `options(mostr.use_r_engine = TRUE)`
# (the pure-R oracle), and multi-threaded execution (`1T` vs `4T`) is checked
# for bit-exact `identical()` equality.

# --- Shared test helpers and cached fixtures ---

perf_with_r_engine <- function(expr) {
  withr::local_options(list(mostr.use_r_engine = TRUE, mostr.threads = 1L))
  force(expr)
}

perf_with_compiled <- function(expr, threads = 1L) {
  withr::local_options(list(
    mostr.use_r_engine = FALSE,
    mostr.threads = as.integer(threads)
  ))
  force(expr)
}

perf_check_numeric_vec <- function(a, b, tol, col_info) {
  if (!is.numeric(a)) {
    return(paste0(col_info, ": expected numeric, got ", typeof(a)))
  }
  if (length(a) != length(b)) {
    return(paste0(col_info, ": length ", length(a), " != ", length(b)))
  }
  if (!identical(is.na(a), is.na(b))) {
    return(paste0(col_info, ": NA mask mismatch"))
  }
  if (!identical(is.nan(a), is.nan(b))) {
    return(paste0(col_info, ": NaN mask mismatch"))
  }
  if (!identical(is.infinite(a), is.infinite(b))) {
    return(paste0(col_info, ": Inf mask mismatch"))
  }
  inf_idx <- is.infinite(a) & is.infinite(b)
  if (any(inf_idx) && !identical(sign(a[inf_idx]), sign(b[inf_idx]))) {
    return(paste0(col_info, ": Inf sign mismatch"))
  }
  fin <- is.finite(a) & is.finite(b)
  if (any(fin)) {
    diff <- max(abs(a[fin] - b[fin]))
    if (diff > tol) {
      return(paste0(
        col_info,
        ": max |diff| = ",
        format(diff, digits = 6),
        " > ",
        tol
      ))
    }
  }
  NULL
}

perf_expect_parity <- function(
  compiled,
  ref,
  tol = 1e-12,
  label = NULL,
  strict_col_order = TRUE
) {
  problems <- character()
  prefix <- if (is.null(label)) "" else paste0(label, ": ")

  if (is.data.frame(ref)) {
    if (!inherits(compiled, class(ref)[1L])) {
      problems <- c(
        problems,
        paste0(prefix, "class mismatch: ", paste(class(compiled), collapse = "/"))
      )
    }
    if (!identical(dim(compiled), dim(ref))) {
      problems <- c(
        problems,
        paste0(
          prefix,
          "dim ",
          paste(dim(compiled), collapse = "x"),
          " != ",
          paste(dim(ref), collapse = "x")
        )
      )
    }
    if (isTRUE(strict_col_order)) {
      if (!identical(names(compiled), names(ref))) {
        problems <- c(problems, paste0(prefix, "column name/order mismatch"))
      }
    } else if (!setequal(names(compiled), names(ref))) {
      problems <- c(problems, paste0(prefix, "column name set mismatch"))
    }
    if (length(problems) == 0L) {
      for (nm in names(ref)) {
        a <- compiled[[nm]]
        b <- ref[[nm]]
        col_info <- paste0(prefix, "[", nm, "]")
        if (is.numeric(b)) {
          msg <- perf_check_numeric_vec(a, b, tol, col_info)
          if (!is.null(msg)) {
            problems <- c(problems, msg)
          }
        } else if (!identical(a, b)) {
          problems <- c(problems, paste0(col_info, ": non-numeric mismatch"))
        }
      }
    }
    expect_identical(problems, character(), info = label)

    draws_c <- tryCatch(get_draws(compiled), error = function(e) NULL)
    draws_r <- tryCatch(get_draws(ref), error = function(e) NULL)
    if (!is.null(draws_r)) {
      expect_false(is.null(draws_c), info = paste(label, "(draws)"))
      perf_expect_parity(
        draws_c,
        draws_r,
        tol = tol,
        label = paste(label, "(draws)"),
        strict_col_order = FALSE
      )
    }
    return(invisible(NULL))
  }

  if (!identical(dim(compiled), dim(ref))) {
    problems <- c(problems, paste0(prefix, "dim mismatch"))
  }
  if (!identical(dimnames(compiled), dimnames(ref))) {
    problems <- c(problems, paste0(prefix, "dimnames mismatch"))
  }
  msg <- perf_check_numeric_vec(as.numeric(compiled), as.numeric(ref), tol, prefix)
  if (!is.null(msg)) {
    problems <- c(problems, msg)
  }
  expect_identical(problems, character(), info = label)
  invisible(NULL)
}

# Compact deterministic 4-state Markov panel (state 4 absorbing, 64 patients,
# 5 visits) with continuous `age`, discrete `tx`/`marker`, weights `w`, and
# second-order `ypprev`. Cached once per test session.
perf_panel_data <- local({
  cached <- NULL
  function() {
    if (!is.null(cached)) {
      return(cached)
    }
    cached <<- withr::with_seed(20261217L, {
      n_id <- 64L
      n_times <- 5L
      n_states <- 4L
      rows <- vector("list", n_id)
      for (i in seq_len(n_id)) {
        tx <- if (i <= n_id %/% 2L) 0 else 1
        marker <- if (i %% 3L == 0L) 1L else 0L
        age <- round(stats::rnorm(1L, 0, 1), 2)
        wt <- round(stats::runif(1L, 0.6, 1.8), 3)
        y_hist <- integer(n_times + 2L)
        y_hist[1L] <- ((i - 1L) %% 3L) + 1L
        y_hist[2L] <- ((i + 1L) %% 3L) + 1L
        for (t_idx in seq_len(n_times)) {
          yp <- y_hist[t_idx + 1L]
          ypp <- y_hist[t_idx]
          if (yp == n_states) {
            y_hist[t_idx + 2L] <- n_states
            next
          }
          alpha <- c(1.1, -0.15, -1.55)
          base <- 0.55 * (yp - 2) +
            0.18 * (ypp - 2) -
            0.12 * t_idx +
            0.40 * tx +
            0.22 * age +
            0.06 * age * t_idx +
            0.15 * marker
          h <- c(0, 0.35, -0.45)
          eta <- alpha + base + h * (0.45 * tx - 0.12 * t_idx)
          cum_p <- stats::plogis(eta)
          probs <- c(
            1 - cum_p[1L],
            cum_p[1L] - cum_p[2L],
            cum_p[2L] - cum_p[3L],
            cum_p[3L]
          )
          probs <- pmax(probs, 1e-4)
          probs <- probs / sum(probs)
          y_hist[t_idx + 2L] <- sample.int(n_states, 1L, prob = probs)
        }
        keep_t <- seq_len(n_times)[y_hist[2:(n_times + 1L)] < n_states]
        rows[[i]] <- data.frame(
          id = i,
          time = keep_t,
          y = y_hist[keep_t + 2L],
          yprev = factor(y_hist[keep_t + 1L], levels = 1:3),
          ypprev = factor(y_hist[keep_t], levels = 1:3),
          tx = tx,
          age = age,
          marker = marker,
          w = rep(wt, length(keep_t))
        )
      }
      d <- do.call(rbind, rows)
      rownames(d) <- NULL
      d
    })
    cached
  }
})

perf_profiles <- function(n = 8L) {
  d <- perf_panel_data()
  p <- d[d$time == 1L, , drop = FALSE]
  # Include repeated covariate profiles so profile dedup actually compresses.
  idx <- c(1L, 2L, 1L, 3L, 2L, 4L, 5L, 6L, 7L, 8L, 1L, 4L)
  p_dup <- p[idx[seq_len(min(n, length(idx)))], , drop = FALSE]
  p_dup$id <- seq_len(nrow(p_dup))
  rownames(p_dup) <- NULL
  p_dup
}

perf_orm_fixtures <- local({
  cached <- NULL
  function() {
    if (!is.null(cached)) {
      return(cached)
    }
    d <- perf_panel_data()
    d_na <- d
    d_na$y[d_na$id %in% c(1L, 5L, 12L) & d_na$time == 1L] <- NA

    cached <<- list(
      po_disc = mostm(
        ordered(y) ~ yprev + time + tx + marker,
        data = d,
        id_var = "id",
        absorb = "4",
        engine = "orm"
      ),
      po_cont_vis = mostm(
        ordered(y) ~ yprev + age * time + tx + marker,
        data = d,
        id_var = "id",
        absorb = "4",
        engine = "orm"
      ),
      po_cont_yprev = mostm(
        ordered(y) ~ yprev * age + time + tx + marker,
        data = d,
        id_var = "id",
        absorb = "4",
        engine = "orm"
      ),
      order2 = mostm(
        ordered(y) ~ yprev + ypprev + time + tx + age + marker,
        data = d,
        id_var = "id",
        p2_var = "ypprev",
        absorb = "4",
        engine = "orm"
      ),
      yde_1col = mostm(
        ordered(y) ~ yprev + time + tx + marker,
        yde = ~ time + tx,
        ytrans = function(y) as.numeric(y) - 1,
        data = d,
        id_var = "id",
        absorb = "4",
        engine = "orm"
      ),
      yde_multi = mostm(
        ordered(y) ~ yprev + time + tx + marker,
        yde = ~ tx,
        ytrans = function(y) {
          yn <- as.numeric(y) - 1
          cbind(yn, yn^2)
        },
        data = d,
        id_var = "id",
        absorb = "4",
        engine = "orm"
      ),
      yde_all = mostm(
        ordered(y) ~ yprev + time + tx + marker,
        yde = ~ tx,
        ytrans = "all",
        data = d,
        id_var = "id",
        absorb = "4",
        engine = "orm"
      ),
      po_na_day1 = mostm(
        ordered(y) ~ yprev + time + tx + age,
        data = d_na,
        id_var = "id",
        first_followup_time = 1,
        absorb = "4",
        engine = "orm"
      )
    )
    cached
  }
})

perf_vglm_fixtures <- local({
  cached <- NULL
  function() {
    if (!is.null(cached)) {
      return(cached)
    }
    d <- perf_panel_data()
    cached <<- list(
      po = mostm(
        ordered(y) ~ yprev + time + tx + age + marker,
        family = VGAM::cumulative(reverse = TRUE, parallel = TRUE),
        data = d,
        id_var = "id",
        absorb = "4",
        engine = "vglm"
      ),
      ppo_tx = mostm(
        ordered(y) ~ yprev + time + tx + age + marker,
        family = VGAM::cumulative(reverse = TRUE, parallel = FALSE ~ tx),
        data = d,
        id_var = "id",
        absorb = "4",
        engine = "vglm"
      ),
      ppo_time = mostm(
        ordered(y) ~ yprev + time + tx + marker,
        family = VGAM::cumulative(reverse = TRUE, parallel = FALSE ~ time),
        data = d,
        id_var = "id",
        absorb = "4",
        engine = "vglm"
      )
    )
    cached
  }
})

# Build realistic `fake_borm` fixtures that carry genuine `Design`/`sformula`
# (and `zDesign`/`zsformula` for `yde`) copied from matching `orm` fits so that
# both the split-design C++ kernel (`cpp_run_sop_split_draws`) and the chunked
# BORM path (`borm_chunk_probs`) execute without mocking design builders.
make_realistic_borm_fixture <- function(
  orm_model,
  n_draws = 20L,
  cluster_ids = NULL,
  p2_var = NULL,
  seed = 77L
) {
  fit_orm <- orm_model$fit
  coefs <- stats::coef(fit_orm)
  ns <- fit_orm$non.slopes
  has_yde <- mostr:::orm_has_yde(fit_orm)
  qyde <- if (has_yde) as.integer(fit_orm$qyde) else 0L

  # Small deterministic perturbations around fitted orm coefficients so
  # thresholds stay strictly ordered (no crossings) across all draws.
  draws <- withr::with_seed(seed, {
    mat <- matrix(
      rep(as.numeric(coefs), each = n_draws),
      nrow = n_draws,
      ncol = length(coefs)
    )
    noise <- matrix(
      stats::rnorm(n_draws * length(coefs), mean = 0, sd = 0.04),
      nrow = n_draws,
      ncol = length(coefs)
    )
    mat <- mat + noise
    # Enforce strictly decreasing intercepts in every draw.
    for (r in seq_len(n_draws)) {
      mat[r, seq_len(ns)] <- sort(mat[r, seq_len(ns)], decreasing = TRUE)
    }
    colnames(mat) <- names(coefs)
    mat
  })

  ytrans_fn <- if (has_yde) fit_orm$ytrans else NULL
  gamma_draws <- NULL
  cluster_info <- NULL
  if (!is.null(cluster_ids)) {
    cl_levels <- levels(as.factor(cluster_ids))
    gamma_draws <- withr::with_seed(seed + 1000L, {
      g <- matrix(
        stats::rnorm(n_draws * length(cl_levels), mean = 0, sd = 0.2),
        nrow = n_draws,
        ncol = length(cl_levels)
      )
      colnames(g) <- paste0("gamma[", seq_along(cl_levels), "]")
      g
    })
    cluster_info <- list(name = "id", cluster = cluster_ids)
  }

  raw <- list(
    draws = draws,
    non.slopes = as.integer(ns),
    qyde = qyde,
    ytrans = ytrans_fn,
    family = "logistic",
    yunique = as.character(fit_orm$yunique),
    yname = "y",
    Design = fit_orm$Design,
    sformula = fit_orm$sformula,
    zDesign = if (has_yde) fit_orm$zDesign else NULL,
    zsformula = if (has_yde) fit_orm$zsformula else NULL,
    clusterInfo = cluster_info,
    gamma_draws = gamma_draws
  )
  raw <- structure(Filter(Negate(is.null), raw), class = c("borm", "rms"))

  with_fit_settings(
    raw,
    id_var = "id",
    time_var = "time",
    p_var = "yprev",
    p2_var = p2_var,
    y_levels = as.character(fit_orm$yunique),
    absorb = "4",
    fit_data = orm_model$data$fit
  )
}

perf_borm_fixtures <- local({
  cached <- NULL
  function() {
    if (!is.null(cached)) {
      return(cached)
    }
    d <- perf_panel_data()
    orms <- perf_orm_fixtures()
    orm_o2_yde1 <- mostm(
      ordered(y) ~ yprev + ypprev + time + tx + marker,
      yde = ~ time + tx,
      ytrans = function(y) as.numeric(y) - 1,
      data = d,
      id_var = "id",
      p2_var = "ypprev",
      absorb = "4",
      engine = "orm"
    )
    orm_o2_ydem <- mostm(
      ordered(y) ~ yprev + ypprev + time + tx + marker,
      yde = ~ tx,
      ytrans = function(y) {
        yn <- as.numeric(y) - 1
        cbind(yn, yn^2)
      },
      data = d,
      id_var = "id",
      p2_var = "ypprev",
      absorb = "4",
      engine = "orm"
    )
    cl_ids <- as.character(unique(d$id))
    cached <<- list(
      po_o1 = make_realistic_borm_fixture(
        orms$po_disc,
        n_draws = 20L,
        cluster_ids = cl_ids,
        seed = 71L
      ),
      yde1_o1 = make_realistic_borm_fixture(
        orms$yde_1col,
        n_draws = 20L,
        cluster_ids = cl_ids,
        seed = 72L
      ),
      ydem_o1 = make_realistic_borm_fixture(
        orms$yde_multi,
        n_draws = 20L,
        cluster_ids = cl_ids,
        seed = 73L
      ),
      po_o2 = make_realistic_borm_fixture(
        orms$order2,
        n_draws = 20L,
        cluster_ids = cl_ids,
        p2_var = "ypprev",
        seed = 74L
      ),
      yde1_o2 = make_realistic_borm_fixture(
        orm_o2_yde1,
        n_draws = 16L,
        cluster_ids = cl_ids,
        p2_var = "ypprev",
        seed = 75L
      ),
      ydem_o2 = make_realistic_borm_fixture(
        orm_o2_ydem,
        n_draws = 16L,
        cluster_ids = cl_ids,
        p2_var = "ypprev",
        seed = 76L
      )
    )
    cached
  }
})

# ==============================================================================
# 1. Option validation, OMP env clamping, and direct C++ draw-summary unit tests
#    (Fast and seed-independent: safe to run on CRAN.)
# ==============================================================================

test_that("mostr.threads option validation and OMP env clamping work", {
  withr::local_options(list(mostr.threads = NULL))
  withr::local_envvar(c(OMP_NUM_THREADS = NA, OMP_THREAD_LIMIT = NA))

  expect_identical(mostr:::mostr_option("threads"), 1L)
  expect_identical(mostr:::mostr_resolve_threads(), 1L)
  expect_identical(mostr:::mostr_resolve_threads(use_option = TRUE), 1L)

  withr::with_options(list(mostr.threads = 4), {
    expect_identical(mostr:::mostr_option("threads"), 4L)
    # Without use_option = TRUE, workers = NULL stays single-threaded.
    expect_identical(mostr:::mostr_resolve_threads(workers = NULL, use_option = FALSE), 1L)
    expect_identical(mostr:::mostr_resolve_threads(workers = NULL, use_option = TRUE), 4L)
    expect_identical(
      mostr:::mostr_with_single_thread(mostr:::mostr_resolve_threads(use_option = TRUE)),
      1L
    )
    # Restored after mostr_with_single_thread().
    expect_identical(mostr:::mostr_option("threads"), 4L)
  })

  # Invalid mostr.threads values abort with mostr_error.
  for (bad in list(0, -2, 1.5, "4", NA_integer_, Inf, c(1L, 2L), TRUE)) {
    withr::with_options(list(mostr.threads = bad), {
      expect_error(mostr:::mostr_option("threads"), class = "mostr_error")
    })
  }
  for (bad_w in list(0, -1, NA_real_, Inf, "2", c(1, 2))) {
    expect_error(
      mostr:::mostr_resolve_threads(workers = bad_w),
      class = "mostr_error"
    )
  }

  # OMP_NUM_THREADS and OMP_THREAD_LIMIT clamping (including comma-separated).
  withr::with_options(list(mostr.threads = 8L), {
    withr::with_envvar(c(OMP_NUM_THREADS = "4,2", OMP_THREAD_LIMIT = NA), {
      expect_identical(mostr:::mostr_parse_omp_env("OMP_NUM_THREADS"), 4L)
      expect_identical(mostr:::mostr_omp_env_cap(), 4L)
      expect_identical(mostr:::mostr_resolve_threads(use_option = TRUE), 4L)
      expect_identical(mostr:::mostr_resolve_threads(workers = 6), 4L)
      expect_identical(mostr:::mostr_resolve_threads(workers = 2), 2L)
    })
    withr::with_envvar(c(OMP_NUM_THREADS = "6,2", OMP_THREAD_LIMIT = "3"), {
      expect_identical(mostr:::mostr_omp_env_cap(), 3L)
      expect_identical(mostr:::mostr_resolve_threads(use_option = TRUE), 3L)
      expect_identical(mostr:::mostr_resolve_threads(workers = 5), 3L)
    })
    withr::with_envvar(c(OMP_NUM_THREADS = "2,8", OMP_THREAD_LIMIT = "5,1"), {
      expect_identical(mostr:::mostr_omp_env_cap(), 2L)
      expect_identical(mostr:::mostr_resolve_threads(use_option = TRUE), 2L)
    })
    withr::with_envvar(c(OMP_NUM_THREADS = "invalid", OMP_THREAD_LIMIT = "0"), {
      expect_identical(mostr:::mostr_omp_env_cap(), NA_integer_)
      expect_identical(mostr:::mostr_resolve_threads(use_option = TRUE), 8L)
    })
  })
})

test_that("cpp_summarize_draw_matrix is bit-exact across threads and matches pure R", {
  # On CRAN, respect OpenMP env caps and use at most 2 threads per CRAN policy.
  on_cran <- !identical(Sys.getenv("NOT_CRAN"), "true")
  if (!on_cran) {
    withr::local_envvar(c(OMP_NUM_THREADS = NA, OMP_THREAD_LIMIT = NA))
  }
  n_par <- if (on_cran) 2L else 4L

  # Deterministic 19 x 32 matrix (n_cols >= 16 triggers OpenMP loop).
  n_d <- 19L
  n_c <- 32L
  idx <- seq_len(n_d * n_c)
  mat <- matrix(sin(idx * 0.37) + cos(idx * 0.13) * 0.5, nrow = n_d, ncol = n_c)
  mat[3L, 2L] <- NaN
  mat[7L, 2L] <- NA_real_
  mat[5L, 4L] <- Inf
  mat[9L, 5L] <- -Inf
  mat[, 6L] <- 1.25
  mat[, 7L] <- NaN
  mat[1L:3L, 19L] <- NaN
  mat[4L, 24L] <- Inf

  alpha <- 0.05
  crit <- stats::qnorm(1 - alpha / 2)
  pts <- seq(-1, 1, length.out = n_c)

  problems <- character()
  for (mode in c(0L, 1L, 2L)) {
    for (is_perc in c(TRUE, FALSE)) {
      res_1t <- mostr:::cpp_summarize_draw_matrix(
        mat,
        alpha,
        is_perc,
        crit,
        if (is_perc) numeric() else pts,
        1L,
        mode
      )
      res_par <- mostr:::cpp_summarize_draw_matrix(
        mat,
        alpha,
        is_perc,
        crit,
        if (is_perc) numeric() else pts,
        n_par,
        mode
      )
      if (!identical(res_par, res_1t)) {
        problems <- c(problems, paste0("1T!=", n_par, "T mode=", mode, " perc=", is_perc))
      }

      res_r <- perf_with_r_engine(mostr:::summarize_draw_matrix_native(
        draw_values = mat,
        alpha = alpha,
        is_perc = is_perc,
        critical = crit,
        point_estimates = if (is_perc) numeric() else pts,
        n_threads = 1L,
        summary_mode = mode
      ))
      if (!identical(res_1t$n_nan, res_r$n_nan)) {
        problems <- c(problems, paste0("n_nan mode=", mode, " perc=", is_perc))
      }
      for (field in c("estimate", "conf.low", "conf.high", "std.error")) {
        msg <- perf_check_numeric_vec(
          res_1t[[field]],
          res_r[[field]],
          1e-12,
          paste0("mode=", mode, " perc=", is_perc, " ", field)
        )
        if (!is.null(msg)) {
          problems <- c(problems, msg)
        }
      }
    }
  }
  expect_identical(problems, character())
})

# ==============================================================================
# 2. Exact parity (<= 1e-12) against options(mostr.use_r_engine = TRUE)
# ==============================================================================

test_that("orm PO parity against pure-R engine (discrete, base*time, base*yprev, order 2)", {
  skip_on_cran()
  orms <- perf_orm_fixtures()
  prof <- perf_profiles()
  times <- 1:4

  for (nm in c("po_disc", "po_cont_vis", "po_cont_yprev", "order2")) {
    m <- orms[[nm]]
    perf_expect_parity(
      perf_with_compiled(sops(m, newdata = prof, times = times, ci = FALSE)),
      perf_with_r_engine(sops(m, newdata = prof, times = times, ci = FALSE)),
      label = paste(nm, "sops")
    )
    perf_expect_parity(
      perf_with_compiled(avg_sops(m, newdata = prof, times = times, ci = FALSE)),
      perf_with_r_engine(avg_sops(m, newdata = prof, times = times, ci = FALSE)),
      label = paste(nm, "avg_sops")
    )
    perf_expect_parity(
      perf_with_compiled(avg_sops(
        m,
        newdata = prof,
        variables = list(tx = c(0, 1)),
        by = "marker",
        times = times,
        ci = FALSE
      )),
      perf_with_r_engine(avg_sops(
        m,
        newdata = prof,
        variables = list(tx = c(0, 1)),
        by = "marker",
        times = times,
        ci = FALSE
      )),
      label = paste(nm, "avg_sops by+vars")
    )
    perf_expect_parity(
      perf_with_compiled(state_time(m, newdata = prof, times = times, state_sets = list(good = 1:2), ci = FALSE)),
      perf_with_r_engine(state_time(m, newdata = prof, times = times, state_sets = list(good = 1:2), ci = FALSE)),
      label = paste(nm, "state_time")
    )
    perf_expect_parity(
      perf_with_compiled(avg_state_time(m, newdata = prof, times = times, state_sets = list(good = 1:2), by = "marker", ci = FALSE)),
      perf_with_r_engine(avg_state_time(m, newdata = prof, times = times, state_sets = list(good = 1:2), by = "marker", ci = FALSE)),
      label = paste(nm, "avg_state_time")
    )
    perf_expect_parity(
      perf_with_compiled(comparisons(m, newdata = prof, variables = list(tx = c(0, 1)), times = times, estimand = "time_in_state", state_sets = list(good = 1:2), ci = FALSE)),
      perf_with_r_engine(comparisons(m, newdata = prof, variables = list(tx = c(0, 1)), times = times, estimand = "time_in_state", state_sets = list(good = 1:2), ci = FALSE)),
      label = paste(nm, "comparisons")
    )
    for (est in c("sop", "time_in_state", "time_benefit")) {
      extra <- if (est == "time_benefit") {
        list()
      } else {
        list(state_sets = list(good = 1:2))
      }
      c_args <- c(
        list(
          m,
          newdata = prof,
          variables = list(tx = c(0, 1)),
          by = "marker",
          times = times,
          estimand = est,
          ci = FALSE
        ),
        extra
      )
      perf_expect_parity(
        perf_with_compiled(do.call(avg_comparisons, c_args)),
        perf_with_r_engine(do.call(avg_comparisons, c_args)),
        label = paste(nm, "avg_comparisons", est)
      )
    }

    # MVN inference parity (perc & wald) on avg_sops and avg_comparisons
    avg_obj <- avg_sops(m, newdata = prof, variables = list(tx = c(0, 1)), times = times, ci = FALSE)
    perf_expect_parity(
      perf_with_compiled(inferences(avg_obj, method = "mvn", n_draws = 10L, seed = 101L, conf_type = "perc")),
      perf_with_r_engine(inferences(avg_obj, method = "mvn", n_draws = 10L, seed = 101L, conf_type = "perc")),
      label = paste(nm, "mvn avg_sops perc")
    )
    cmp_tb <- avg_comparisons(m, newdata = prof, variables = list(tx = c(0, 1)), times = times, estimand = "time_benefit", ci = FALSE)
    perf_expect_parity(
      perf_with_compiled(inferences(cmp_tb, method = "mvn", n_draws = 10L, seed = 102L, conf_type = "wald")),
      perf_with_r_engine(inferences(cmp_tb, method = "mvn", n_draws = 10L, seed = 102L, conf_type = "wald")),
      label = paste(nm, "mvn time_benefit wald")
    )
  }

  # FWB & ordinary bootstrap parity on discrete PO + order 2 (stored cohort)
  avg_disc <- avg_sops(orms$po_disc, variables = list(tx = c(0, 1)), times = times, ci = FALSE)
  perf_expect_parity(
    perf_with_compiled(inferences(avg_disc, method = "fwb", n_draws = 4L, seed = 103L, return_draws = TRUE)),
    perf_with_r_engine(inferences(avg_disc, method = "fwb", n_draws = 4L, seed = 103L, return_draws = TRUE)),
    label = "po_disc fwb avg_sops"
  )
  perf_expect_parity(
    perf_with_compiled(inferences(avg_disc, method = "bootstrap", n_draws = 4L, seed = 104L)),
    perf_with_r_engine(inferences(avg_disc, method = "bootstrap", n_draws = 4L, seed = 104L)),
    label = "po_disc bootstrap avg_sops"
  )
  avg_o2 <- avg_sops(orms$order2, variables = list(tx = c(0, 1)), times = times, ci = FALSE)
  perf_expect_parity(
    perf_with_compiled(inferences(avg_o2, method = "fwb", n_draws = 4L, seed = 105L)),
    perf_with_r_engine(inferences(avg_o2, method = "fwb", n_draws = 4L, seed = 105L)),
    label = "order2 fwb avg_sops"
  )
})

test_that("orm yde/ytrans parity against pure-R engine (1-col, multi-col, all)", {
  skip_on_cran()
  orms <- perf_orm_fixtures()
  prof <- perf_profiles()
  times <- 1:4

  for (nm in c("yde_1col", "yde_multi", "yde_all")) {
    m <- orms[[nm]]
    perf_expect_parity(
      perf_with_compiled(sops(m, newdata = prof, times = times, ci = FALSE)),
      perf_with_r_engine(sops(m, newdata = prof, times = times, ci = FALSE)),
      label = paste(nm, "sops")
    )
    avg_obj <- avg_sops(m, newdata = prof, variables = list(tx = c(0, 1)), by = "marker", times = times, ci = FALSE)
    perf_expect_parity(
      perf_with_compiled(avg_sops(m, newdata = prof, variables = list(tx = c(0, 1)), by = "marker", times = times, ci = FALSE)),
      perf_with_r_engine(avg_sops(m, newdata = prof, variables = list(tx = c(0, 1)), by = "marker", times = times, ci = FALSE)),
      label = paste(nm, "avg_sops")
    )
    perf_expect_parity(
      perf_with_compiled(avg_state_time(m, newdata = prof, times = times, state_sets = list(good = 1:2), ci = FALSE)),
      perf_with_r_engine(avg_state_time(m, newdata = prof, times = times, state_sets = list(good = 1:2), ci = FALSE)),
      label = paste(nm, "avg_state_time")
    )
    perf_expect_parity(
      perf_with_compiled(avg_comparisons(m, newdata = prof, variables = list(tx = c(0, 1)), times = times, estimand = "time_benefit", ci = FALSE)),
      perf_with_r_engine(avg_comparisons(m, newdata = prof, variables = list(tx = c(0, 1)), times = times, estimand = "time_benefit", ci = FALSE)),
      label = paste(nm, "avg_comparisons time_benefit")
    )
    perf_expect_parity(
      perf_with_compiled(inferences(avg_obj, method = "mvn", n_draws = 8L, seed = 110L)),
      perf_with_r_engine(inferences(avg_obj, method = "mvn", n_draws = 8L, seed = 110L)),
      label = paste(nm, "mvn avg_sops")
    )
    avg_stored <- avg_sops(m, variables = list(tx = c(0, 1)), times = 1:3, ci = FALSE)
    perf_expect_parity(
      perf_with_compiled(inferences(avg_stored, method = "fwb", n_draws = 3L, seed = 111L)),
      perf_with_r_engine(inferences(avg_stored, method = "fwb", n_draws = 3L, seed = 111L)),
      label = paste(nm, "fwb avg_sops")
    )
  }
})

test_that("vglm PO and PPO parity against pure-R engine", {
  skip_on_cran()
  skip_if_not_installed("VGAM")
  vglms <- perf_vglm_fixtures()
  prof <- perf_profiles()
  times <- 1:4

  for (nm in c("po", "ppo_tx", "ppo_time")) {
    m <- vglms[[nm]]
    perf_expect_parity(
      perf_with_compiled(sops(m, newdata = prof, times = times, ci = FALSE)),
      perf_with_r_engine(sops(m, newdata = prof, times = times, ci = FALSE)),
      label = paste("vglm", nm, "sops")
    )
    perf_expect_parity(
      perf_with_compiled(avg_sops(m, newdata = prof, variables = list(tx = c(0, 1)), by = "marker", times = times, ci = FALSE)),
      perf_with_r_engine(avg_sops(m, newdata = prof, variables = list(tx = c(0, 1)), by = "marker", times = times, ci = FALSE)),
      label = paste("vglm", nm, "avg_sops")
    )
    perf_expect_parity(
      perf_with_compiled(state_time(m, newdata = prof, times = times, state_sets = list(good = 1:2), ci = FALSE)),
      perf_with_r_engine(state_time(m, newdata = prof, times = times, state_sets = list(good = 1:2), ci = FALSE)),
      label = paste("vglm", nm, "state_time")
    )
    perf_expect_parity(
      perf_with_compiled(avg_state_time(m, newdata = prof, times = times, state_sets = list(good = 1:2), ci = FALSE)),
      perf_with_r_engine(avg_state_time(m, newdata = prof, times = times, state_sets = list(good = 1:2), ci = FALSE)),
      label = paste("vglm", nm, "avg_state_time")
    )
    perf_expect_parity(
      perf_with_compiled(comparisons(m, newdata = prof, variables = list(tx = c(0, 1)), times = times, estimand = "sop", state_sets = list(good = 1:2), ci = FALSE)),
      perf_with_r_engine(comparisons(m, newdata = prof, variables = list(tx = c(0, 1)), times = times, estimand = "sop", state_sets = list(good = 1:2), ci = FALSE)),
      label = paste("vglm", nm, "comparisons")
    )
    for (est in c("sop", "time_in_state", "time_benefit")) {
      extra <- if (est == "time_benefit") list() else list(state_sets = list(good = 1:2))
      c_args <- c(
        list(
          m,
          newdata = prof,
          variables = list(tx = c(0, 1)),
          times = times,
          estimand = est,
          ci = FALSE
        ),
        extra
      )
      perf_expect_parity(
        perf_with_compiled(do.call(avg_comparisons, c_args)),
        perf_with_r_engine(do.call(avg_comparisons, c_args)),
        label = paste("vglm", nm, "avg_comparisons", est)
      )
    }

    avg_obj <- avg_sops(m, newdata = prof, variables = list(tx = c(0, 1)), times = times, ci = FALSE)
    perf_expect_parity(
      perf_with_compiled(inferences(avg_obj, method = "mvn", n_draws = 10L, seed = 120L)),
      perf_with_r_engine(inferences(avg_obj, method = "mvn", n_draws = 10L, seed = 120L)),
      label = paste("vglm", nm, "mvn")
    )
  }

  # FWB with use_coefstart = TRUE on vglm PPO (stored cohort)
  avg_ppo <- avg_sops(vglms$ppo_tx, variables = list(tx = c(0, 1)), times = 1:3, ci = FALSE)
  perf_expect_parity(
    perf_with_compiled(inferences(avg_ppo, method = "fwb", n_draws = 3L, seed = 121L, use_coefstart = TRUE)),
    perf_with_r_engine(inferences(avg_ppo, method = "fwb", n_draws = 3L, seed = 121L, use_coefstart = TRUE)),
    label = "vglm ppo_tx fwb coefstart"
  )
})

test_that("borm mock fixtures parity against pure-R engine (PO, yde, cluster RE, Order 1 & 2)", {
  skip_on_cran()
  borms <- perf_borm_fixtures()
  prof <- perf_profiles()
  times <- 1:4

  # Verify 1st-order borm fixtures genuinely build split plans (exercising cpp_run_sop_split_draws).
  for (nm in c("po_o1", "yde1_o1", "ydem_o1")) {
    settings <- mostr:::resolve_markov_settings(borms[[nm]])
    sp <- perf_with_compiled(mostr:::build_sop_split_plan(
      model = borms[[nm]],
      newdata_u = prof,
      times = times,
      settings = settings
    ))
    expect_s3_class(sp, "markov_sop_split_plan")
  }

  cases <- list(
    list(name = "po_o1", include_re = FALSE),
    list(name = "po_o1", include_re = TRUE),
    list(name = "yde1_o1", include_re = FALSE),
    list(name = "yde1_o1", include_re = TRUE),
    list(name = "ydem_o1", include_re = FALSE),
    list(name = "po_o2", include_re = FALSE),
    list(name = "po_o2", include_re = TRUE),
    list(name = "yde1_o2", include_re = FALSE),
    list(name = "ydem_o2", include_re = FALSE)
  )

  for (cs in cases) {
    m <- borms[[cs$name]]
    lbl <- paste0("borm ", cs$name, if (cs$include_re) " +RE" else "")
    re <- cs$include_re
    perf_expect_parity(
      perf_with_compiled(sops(m, newdata = prof, times = 1:3, include_re = re, n_draws = 8L, seed = 130L, return_draws = TRUE)),
      perf_with_r_engine(sops(m, newdata = prof, times = 1:3, include_re = re, n_draws = 8L, seed = 130L, return_draws = TRUE)),
      label = paste(lbl, "sops")
    )
    perf_expect_parity(
      perf_with_compiled(avg_sops(m, newdata = prof, variables = list(tx = c(0, 1)), by = "marker", times = 1:3, include_re = re, n_draws = 8L, seed = 130L, posterior_summary = "mean", return_draws = TRUE)),
      perf_with_r_engine(avg_sops(m, newdata = prof, variables = list(tx = c(0, 1)), by = "marker", times = 1:3, include_re = re, n_draws = 8L, seed = 130L, posterior_summary = "mean", return_draws = TRUE)),
      label = paste(lbl, "avg_sops mean")
    )
    perf_expect_parity(
      perf_with_compiled(avg_sops(m, newdata = prof, variables = list(tx = c(0, 1)), times = 1:3, include_re = re, n_draws = 8L, seed = 130L, posterior_summary = "median")),
      perf_with_r_engine(avg_sops(m, newdata = prof, variables = list(tx = c(0, 1)), times = 1:3, include_re = re, n_draws = 8L, seed = 130L, posterior_summary = "median")),
      label = paste(lbl, "avg_sops median")
    )
    perf_expect_parity(
      perf_with_compiled(state_time(m, newdata = prof, times = 1:3, state_sets = list(good = 1:2), include_re = re, n_draws = 8L, seed = 130L)),
      perf_with_r_engine(state_time(m, newdata = prof, times = 1:3, state_sets = list(good = 1:2), include_re = re, n_draws = 8L, seed = 130L)),
      label = paste(lbl, "state_time")
    )
    perf_expect_parity(
      perf_with_compiled(avg_state_time(m, newdata = prof, times = 1:3, state_sets = list(good = 1:2), by = "marker", include_re = re, n_draws = 8L, seed = 130L)),
      perf_with_r_engine(avg_state_time(m, newdata = prof, times = 1:3, state_sets = list(good = 1:2), by = "marker", include_re = re, n_draws = 8L, seed = 130L)),
      label = paste(lbl, "avg_state_time")
    )
    perf_expect_parity(
      perf_with_compiled(comparisons(m, newdata = prof, variables = list(tx = c(0, 1)), times = 1:3, estimand = "time_in_state", state_sets = list(good = 1:2), include_re = re, n_draws = 8L, seed = 130L)),
      perf_with_r_engine(comparisons(m, newdata = prof, variables = list(tx = c(0, 1)), times = 1:3, estimand = "time_in_state", state_sets = list(good = 1:2), include_re = re, n_draws = 8L, seed = 130L)),
      label = paste(lbl, "comparisons")
    )
    for (est in c("sop", "time_in_state", "time_benefit")) {
      extra <- if (est == "time_benefit") list() else list(state_sets = list(good = 1:2))
      c_args <- c(
        list(
          m,
          newdata = prof,
          variables = list(tx = c(0, 1)),
          by = "marker",
          times = 1:3,
          estimand = est,
          include_re = re,
          n_draws = 8L,
          seed = 130L
        ),
        extra
      )
      perf_expect_parity(
        perf_with_compiled(do.call(avg_comparisons, c_args)),
        perf_with_r_engine(do.call(avg_comparisons, c_args)),
        label = paste(lbl, "avg_comparisons", est)
      )
    }
  }
})

# ==============================================================================
# 3. Starting-state collapse parity (Order 1 & 2, including yprev variables/by)
# ==============================================================================

test_that("starting-state collapse parity for Order 1 & 2 including yprev variables and by", {
  skip_on_cran()
  orms <- perf_orm_fixtures()
  prof <- perf_profiles()
  times <- 1:4

  for (nm in c("po_disc", "po_cont_yprev", "order2")) {
    m <- orms[[nm]]

    # by = "yprev": starting state MUST NOT collapse across groups.
    perf_expect_parity(
      perf_with_compiled(avg_sops(m, newdata = prof, by = "yprev", times = times, ci = FALSE)),
      perf_with_r_engine(avg_sops(m, newdata = prof, by = "yprev", times = times, ci = FALSE)),
      label = paste(nm, "by=yprev")
    )
    # variables = list(yprev = ...): starting state MUST NOT collapse.
    perf_expect_parity(
      perf_with_compiled(avg_sops(m, newdata = prof, variables = list(yprev = c("1", "2")), times = times, ci = FALSE)),
      perf_with_r_engine(avg_sops(m, newdata = prof, variables = list(yprev = c("1", "2")), times = times, ci = FALSE)),
      label = paste(nm, "vars=yprev")
    )
    perf_expect_parity(
      perf_with_compiled(avg_state_time(m, newdata = prof, variables = list(yprev = c("1", "2")), times = times, state_sets = list(good = 1:2), ci = FALSE)),
      perf_with_r_engine(avg_state_time(m, newdata = prof, variables = list(yprev = c("1", "2")), times = times, state_sets = list(good = 1:2), ci = FALSE)),
      label = paste(nm, "avg_state_time vars=yprev")
    )
    perf_expect_parity(
      perf_with_compiled(avg_comparisons(m, newdata = prof, variables = list(yprev = c("1", "2")), times = times, estimand = "time_in_state", state_sets = list(good = 1:2), ci = FALSE)),
      perf_with_r_engine(avg_comparisons(m, newdata = prof, variables = list(yprev = c("1", "2")), times = times, estimand = "time_in_state", state_sets = list(good = 1:2), ci = FALSE)),
      label = paste(nm, "avg_comparisons vars=yprev")
    )

    # MVN inference with by = "yprev" and variables = list(yprev = ...)
    avg_by_yp <- avg_sops(m, newdata = prof, by = "yprev", times = times, ci = FALSE)
    perf_expect_parity(
      perf_with_compiled(inferences(avg_by_yp, method = "mvn", n_draws = 10L, seed = 140L)),
      perf_with_r_engine(inferences(avg_by_yp, method = "mvn", n_draws = 10L, seed = 140L)),
      label = paste(nm, "mvn by=yprev")
    )
    avg_var_yp <- avg_sops(m, newdata = prof, variables = list(yprev = c("1", "2")), times = times, ci = FALSE)
    perf_expect_parity(
      perf_with_compiled(inferences(avg_var_yp, method = "mvn", n_draws = 10L, seed = 141L)),
      perf_with_r_engine(inferences(avg_var_yp, method = "mvn", n_draws = 10L, seed = 141L)),
      label = paste(nm, "mvn vars=yprev")
    )
  }

  # Order 2 with by = "ypprev" and variables = list(ypprev = ...)
  perf_expect_parity(
    perf_with_compiled(avg_sops(orms$order2, newdata = prof, by = "ypprev", times = times, ci = FALSE)),
    perf_with_r_engine(avg_sops(orms$order2, newdata = prof, by = "ypprev", times = times, ci = FALSE)),
    label = "order2 by=ypprev"
  )
  perf_expect_parity(
    perf_with_compiled(avg_sops(orms$order2, newdata = prof, variables = list(ypprev = c("1", "3")), times = times, ci = FALSE)),
    perf_with_r_engine(avg_sops(orms$order2, newdata = prof, variables = list(ypprev = c("1", "3")), times = times, ci = FALSE)),
    label = "order2 vars=ypprev"
  )
})

# ==============================================================================
# 4. 1T == 4T bit-exact identical() across MVN, borm, and draw summary kernels
# ==============================================================================

test_that("1T == 4T bit-exact identical() across MVN, borm, and draw summary kernels", {
  skip_on_cran()
  withr::local_envvar(c(OMP_NUM_THREADS = NA, OMP_THREAD_LIMIT = NA))
  expect_identical(mostr:::mostr_resolve_threads(workers = 4), 4L)

  orms <- perf_orm_fixtures()
  vglms <- perf_vglm_fixtures()
  borms <- perf_borm_fixtures()
  prof <- perf_profiles()
  times <- 1:4

  # MVN inferences: workers = 1 vs workers = 4 across PO, yde, PPO, order 2.
  mvn_models <- list(
    orm_po = orms$po_cont_vis,
    orm_yde = orms$yde_multi,
    orm_o2 = orms$order2,
    vglm_ppo = vglms$ppo_tx
  )
  for (nm in names(mvn_models)) {
    m <- mvn_models[[nm]]
    obj_sops <- avg_sops(m, newdata = prof, variables = list(tx = c(0, 1)), times = times, ci = FALSE)
    expect_identical(
      perf_with_compiled(inferences(obj_sops, method = "mvn", n_draws = 24L, seed = 201L, workers = 1)),
      perf_with_compiled(inferences(obj_sops, method = "mvn", n_draws = 24L, seed = 201L, workers = 4)),
      info = paste("1T==4T MVN avg_sops", nm)
    )
    obj_time <- avg_state_time(m, newdata = prof, variables = list(tx = c(0, 1)), times = times, state_sets = list(good = 1:2), ci = FALSE)
    expect_identical(
      perf_with_compiled(inferences(obj_time, method = "mvn", n_draws = 24L, seed = 202L, workers = 1)),
      perf_with_compiled(inferences(obj_time, method = "mvn", n_draws = 24L, seed = 202L, workers = 4)),
      info = paste("1T==4T MVN avg_state_time", nm)
    )
    obj_tb <- avg_comparisons(m, newdata = prof, variables = list(tx = c(0, 1)), times = times, estimand = "time_benefit", ci = FALSE)
    expect_identical(
      perf_with_compiled(inferences(obj_tb, method = "mvn", n_draws = 24L, seed = 203L, workers = 1)),
      perf_with_compiled(inferences(obj_tb, method = "mvn", n_draws = 24L, seed = 203L, workers = 4)),
      info = paste("1T==4T MVN time_benefit", nm)
    )
  }

  # BORM avg_sops, avg_state_time, avg_comparisons: mostr.threads = 1L vs 4L.
  borm_cases <- list(
    list(m = borms$po_o1, re = TRUE, label = "po_o1+RE"),
    list(m = borms$ydem_o1, re = FALSE, label = "ydem_o1"),
    list(m = borms$po_o2, re = TRUE, label = "po_o2+RE")
  )
  for (bc in borm_cases) {
    expect_identical(
      perf_with_compiled(avg_sops(bc$m, newdata = prof, variables = list(tx = c(0, 1)), times = times, include_re = bc$re, n_draws = 20L, seed = 204L), threads = 1L),
      perf_with_compiled(avg_sops(bc$m, newdata = prof, variables = list(tx = c(0, 1)), times = times, include_re = bc$re, n_draws = 20L, seed = 204L), threads = 4L),
      info = paste("1T==4T borm avg_sops", bc$label)
    )
    expect_identical(
      perf_with_compiled(avg_state_time(bc$m, newdata = prof, times = times, state_sets = list(good = 1:2), include_re = bc$re, n_draws = 20L, seed = 204L), threads = 1L),
      perf_with_compiled(avg_state_time(bc$m, newdata = prof, times = times, state_sets = list(good = 1:2), include_re = bc$re, n_draws = 20L, seed = 204L), threads = 4L),
      info = paste("1T==4T borm avg_state_time", bc$label)
    )
    for (est in c("sop", "time_in_state", "time_benefit")) {
      extra <- if (est == "time_benefit") list() else list(state_sets = list(good = 1:2))
      c_args <- c(
        list(
          bc$m,
          newdata = prof,
          variables = list(tx = c(0, 1)),
          times = times,
          estimand = est,
          include_re = bc$re,
          n_draws = 20L,
          seed = 204L
        ),
        extra
      )
      expect_identical(
        perf_with_compiled(do.call(avg_comparisons, c_args), threads = 1L),
        perf_with_compiled(do.call(avg_comparisons, c_args), threads = 4L),
        info = paste("1T==4T borm avg_comparisons", est, bc$label)
      )
    }
  }
})

# ==============================================================================
# 5. Pure-R SOP/summary guarantee under options(mostr.use_r_engine = TRUE)
# ==============================================================================

test_that("SOP recursion, deduplication, and draw-summary C++ kernels are bypassed under options(mostr.use_r_engine = TRUE)", {
  skip_on_cran()
  orms <- perf_orm_fixtures()
  vglms <- perf_vglm_fixtures()
  borms <- perf_borm_fixtures()
  prof <- perf_profiles(n = 8L)
  times <- 1:3

  forbid_cpp <- function(name) {
    force(name)
    function(...) stop("Forbidden C++ kernel called under use_r_engine = TRUE: ", name)
  }

  local_mocked_bindings(
    cpp_markov_update_logits = forbid_cpp("cpp_markov_update_logits"),
    cpp_markov_update_po = forbid_cpp("cpp_markov_update_po"),
    cpp_run_sop_delta = forbid_cpp("cpp_run_sop_delta"),
    cpp_sample_categorical_rows = forbid_cpp("cpp_sample_categorical_rows"),
    cpp_reduce_sops_draws = forbid_cpp("cpp_reduce_sops_draws"),
    cpp_markov_update_draws = forbid_cpp("cpp_markov_update_draws"),
    cpp_markov_update_second_order = forbid_cpp("cpp_markov_update_second_order"),
    cpp_blrm_probabilities = forbid_cpp("cpp_blrm_probabilities"),
    cpp_markov_update_second_order_po = forbid_cpp("cpp_markov_update_second_order_po"),
    cpp_logits_to_probs_draws = forbid_cpp("cpp_logits_to_probs_draws"),
    cpp_logits_to_probs_draws_mt = forbid_cpp("cpp_logits_to_probs_draws_mt"),
    cpp_markov_update_second_order_draws = forbid_cpp("cpp_markov_update_second_order_draws"),
    cpp_dedup_profiles = forbid_cpp("cpp_dedup_profiles"),
    cpp_summarize_draw_matrix = forbid_cpp("cpp_summarize_draw_matrix"),
    cpp_run_sop_split_draws = forbid_cpp("cpp_run_sop_split_draws")
  )

  withr::local_options(list(mostr.use_r_engine = TRUE, mostr.threads = 1L))

  # Direct native wrapper fallbacks / guards
  dd <- mostr:::dedup_profiles_native(list(a = c(1, 2, 1), b = c("x", "y", "x")))
  expect_identical(dd$first_idx, c(1L, 2L))
  sm <- mostr:::summarize_draw_matrix_native(matrix(1:12, nrow = 4L, ncol = 3L), alpha = 0.05)
  expect_length(sm$conf.low, 3L)
  expect_error(
    mostr:::run_sop_split_draws_native(
      matrix(0, 1, 0), matrix(0, 1, 0), matrix(0, 1, 0), matrix(0, 1, 0),
      matrix(0, 1, 0), matrix(0, 1, 0), matrix(0, 1, 0), matrix(0, 1, 0),
      integer(), integer(), integer(), integer(), integer(), integer(),
      matrix(0, 1, 1), matrix(0, 0, 1), matrix(0, 0, 1),
      matrix(0, 0, 0), matrix(0, 0, 0), 1L, 2L, 1L,
      integer(), numeric(), 0L, integer(), numeric(), 1L
    ),
    class = "mostr_error"
  )

  # Frequentist orm (PO & yde) end-to-end (SOP recursion & summary stay pure-R;
  # `cpp_sobol_owen_normal` is intentionally shared so MVN draws match).
  expect_s3_class(sops(orms$po_disc, newdata = prof, times = times, ci = FALSE), "markov_sops")
  avg_po <- avg_sops(orms$po_disc, newdata = prof, variables = list(tx = c(0, 1)), times = times, ci = FALSE)
  expect_s3_class(avg_po, "markov_avg_sops")
  expect_s3_class(state_time(orms$po_disc, newdata = prof, times = times, state_sets = list(g = 1:2), ci = FALSE), "markov_state_time")
  expect_s3_class(avg_state_time(orms$po_disc, newdata = prof, times = times, state_sets = list(g = 1:2), ci = FALSE), "markov_avg_state_time")
  expect_s3_class(comparisons(orms$po_disc, newdata = prof, variables = list(tx = c(0, 1)), times = times, state_sets = list(g = 1:2), ci = FALSE), "markov_comparisons")
  expect_s3_class(avg_comparisons(orms$po_disc, newdata = prof, variables = list(tx = c(0, 1)), times = times, estimand = "time_benefit", ci = FALSE), "markov_avg_comparisons")
  expect_s3_class(inferences(avg_po, method = "mvn", n_draws = 6L, seed = 301L), "markov_avg_sops")
  avg_po_stored <- avg_sops(orms$po_disc, variables = list(tx = c(0, 1)), times = times, ci = FALSE)
  expect_s3_class(inferences(avg_po_stored, method = "fwb", n_draws = 3L, seed = 302L), "markov_avg_sops")
  expect_s3_class(avg_sops(orms$yde_1col, newdata = prof, times = times, ci = FALSE), "markov_avg_sops")

  # Frequentist vglm PPO
  expect_s3_class(avg_sops(vglms$ppo_tx, newdata = prof, times = times, ci = FALSE), "markov_avg_sops")
  expect_s3_class(avg_comparisons(vglms$ppo_tx, newdata = prof, variables = list(tx = c(0, 1)), times = times, estimand = "time_in_state", state_sets = list(g = 1:2), ci = FALSE), "markov_avg_comparisons")

  # Bayesian borm (Order 1 + RE, Order 2)
  expect_s3_class(sops(borms$po_o1, newdata = prof, times = times, include_re = TRUE, n_draws = 6L, seed = 303L), "markov_sops")
  expect_s3_class(avg_sops(borms$po_o1, newdata = prof, variables = list(tx = c(0, 1)), times = times, include_re = TRUE, n_draws = 6L, seed = 303L), "markov_avg_sops")
  expect_s3_class(avg_state_time(borms$po_o1, newdata = prof, times = times, state_sets = list(g = 1:2), include_re = TRUE, n_draws = 6L, seed = 303L), "markov_avg_state_time")
  expect_s3_class(avg_comparisons(borms$po_o1, newdata = prof, variables = list(tx = c(0, 1)), times = times, estimand = "time_benefit", include_re = TRUE, n_draws = 6L, seed = 303L), "markov_avg_comparisons")
  expect_s3_class(avg_sops(borms$po_o2, newdata = prof, times = times, n_draws = 6L, seed = 303L), "markov_avg_sops")
})

# ==============================================================================
# 6. Audit regressions: by = "time"/"state", by = "estimate", bootstrap_formula_packages
# ==============================================================================

test_that("audit regressions: by = time/state consistency, by = estimate refusal, bootstrap_formula_packages", {
  skip_on_cran()
  orms <- perf_orm_fixtures()
  prof <- perf_profiles()
  prof$estimate <- rep(c("a", "b"), length.out = nrow(prof))
  prof$state <- rep(c("s1", "s2"), length.out = nrow(prof))
  times <- 1:4

  # by = "time" and by = "state" agree between compiled & pure-R and match by = TRUE.
  base_avg <- perf_with_compiled(avg_sops(orms$po_disc, newdata = prof, times = times, ci = FALSE))
  for (by_col in c("time", "state")) {
    comp <- perf_with_compiled(avg_sops(orms$po_disc, newdata = prof, by = by_col, times = times, ci = FALSE))
    ref <- perf_with_r_engine(avg_sops(orms$po_disc, newdata = prof, by = by_col, times = times, ci = FALSE))
    perf_expect_parity(comp, ref, label = paste("by =", by_col))
    perf_expect_parity(comp, base_avg, label = paste("by =", by_col, "vs by=TRUE"))
  }

  base_m <- perf_with_compiled(avg_sops(orms$po_disc, newdata = prof, by = "marker", times = times, ci = FALSE))
  comp_mt <- perf_with_compiled(avg_sops(orms$po_disc, newdata = prof, by = c("marker", "time"), times = times, ci = FALSE))
  ref_mt <- perf_with_r_engine(avg_sops(orms$po_disc, newdata = prof, by = c("marker", "time"), times = times, ci = FALSE))
  perf_expect_parity(comp_mt, ref_mt, label = "by = c(marker, time)")
  perf_expect_parity(comp_mt, base_m, label = "by = c(marker, time) vs by=marker")

  # by = "estimate" is refused everywhere (even when data has an `estimate` column).
  expect_error(
    avg_sops(orms$po_disc, newdata = prof, by = "estimate", times = times),
    "estimate",
    class = "mostr_error"
  )
  expect_error(
    sops(orms$po_disc, newdata = prof, by = "estimate", times = times),
    "estimate",
    class = "mostr_error"
  )
  expect_error(
    avg_state_time(orms$po_disc, newdata = prof, by = "estimate", times = times, state_sets = list(g = 1:2)),
    "estimate",
    class = "mostr_error"
  )
  for (est in c("sop", "time_in_state", "time_benefit")) {
    extra <- if (est == "time_benefit") list() else list(state_sets = list(g = 1:2))
    expect_error(
      do.call(avg_comparisons, c(
        list(
          orms$po_disc,
          newdata = prof,
          variables = list(tx = c(0, 1)),
          by = "estimate",
          times = times,
          estimand = est
        ),
        extra
      )),
      "estimate",
      class = "mostr_error"
    )
  }

  # bootstrap_formula_packages() detects spline namespaces without base/mostr.
  expect_identical(mostr:::bootstrap_formula_packages(NULL), character(0))
  d <- perf_panel_data()
  env_ns <- new.env(parent = globalenv())
  env_ns$ns <- splines::ns
  f_ns <- stats::as.formula("ordered(y) ~ yprev + ns(time, 2) + tx", env = env_ns)
  m_ns <- mostm(
    f_ns,
    family = VGAM::cumulative(reverse = TRUE, parallel = TRUE),
    data = d,
    id_var = "id",
    absorb = "4",
    engine = "vglm"
  )
  pkgs_ns <- mostr:::bootstrap_formula_packages(m_ns)
  expect_true("splines" %in% pkgs_ns)
  expect_false(any(c("base", "mostr") %in% pkgs_ns))

  env_rcs <- new.env(parent = globalenv())
  env_rcs$rcs <- rms::rcs
  f_rcs <- stats::as.formula("ordered(y) ~ yprev + rcs(age, 3) + time + tx", env = env_rcs)
  m_rcs <- mostm(f_rcs, data = d, id_var = "id", absorb = "4", engine = "orm")
  expect_true("rms" %in% mostr:::bootstrap_formula_packages(m_rcs))
})

# ==============================================================================
# 7. Analytical vs FD compute_observed_bread_vglm() parity (<= 1e-9)
# ==============================================================================

test_that("analytical vs FD compute_observed_bread_vglm parity <= 1e-9 (PO, PPO, weighted, offset)", {
  skip_on_cran()
  skip_if_not_installed("VGAM")

  d <- perf_panel_data()
  d$off <- 0.15 * d$age - 0.1 * d$tx

  fits <- list(
    po = VGAM::vglm(
      ordered(y) ~ yprev + time + tx + age,
      family = VGAM::cumulative(reverse = TRUE, parallel = TRUE),
      data = d
    ),
    ppo = VGAM::vglm(
      ordered(y) ~ yprev + time + tx + age,
      family = VGAM::cumulative(reverse = TRUE, parallel = FALSE ~ tx),
      data = d
    ),
    weighted = VGAM::vglm(
      ordered(y) ~ yprev + time + tx + age,
      family = VGAM::cumulative(reverse = TRUE, parallel = TRUE),
      data = d,
      weights = d$w
    ),
    offset = VGAM::vglm(
      ordered(y) ~ yprev + time + tx,
      family = VGAM::cumulative(reverse = TRUE, parallel = TRUE),
      data = d,
      offset = d$off
    ),
    weighted_offset_ppo = VGAM::vglm(
      ordered(y) ~ yprev + time + tx,
      family = VGAM::cumulative(reverse = TRUE, parallel = FALSE ~ tx),
      data = d,
      weights = d$w,
      offset = d$off
    )
  )

  for (nm in names(fits)) {
    fit <- fits[[nm]]
    analytical <- mostr:::compute_observed_bread_vglm(fit)
    # Analytical path reports exact 0 asymmetry.
    expect_identical(analytical$jacobian_asymmetry, 0, info = nm)

    fd <- with_mocked_bindings(
      vglm_cumulative_logit_observed_information = function(...) NULL,
      mostr:::compute_observed_bread_vglm(fit)
    )
    expect_identical(dimnames(analytical$bread), dimnames(fd$bread), info = nm)
    expect_identical(dimnames(analytical$information), dimnames(fd$information), info = nm)
    expect_lte(max(abs(analytical$bread - fd$bread)), 1e-9, label = paste(nm, "bread"))
    rel_info <- max(abs(analytical$information - fd$information)) /
      max(1, max(abs(analytical$information)))
    expect_lte(rel_info, 1e-9, label = paste(nm, "information rel"))

    rc_an <- mostr:::robcov_vglm(fit, cluster = d$id)
    rc_fd <- with_mocked_bindings(
      vglm_cumulative_logit_observed_information = function(...) NULL,
      mostr:::robcov_vglm(fit, cluster = d$id)
    )
    # Central finite-difference bread has O(eps^(2/3)) truncation error (~4e-11),
    # which propagates through B M B to ~2e-10 on macOS ARM64 BLAS/FMA.
    rel_var <- max(abs(rc_an$var - rc_fd$var)) / max(1, max(abs(rc_an$var)))
    expect_lte(rel_var, 1e-9, label = paste(nm, "robcov var rel"))
  }
})

# ==============================================================================
# 8. Direct prepare_fwb_refitter() / run_fwb_refit() vs update_bootstrap_model()
# ==============================================================================

test_that("direct prepare_fwb_refitter / run_fwb_refit matches update_bootstrap_model <= 1e-12", {
  skip_on_cran()
  skip_if_not_installed("VGAM")

  orms <- perf_orm_fixtures()
  vglms <- perf_vglm_fixtures()
  prof <- perf_profiles(n = 6L)

  cases <- list(
    list(name = "orm_po", model = orms$po_disc, use_coefstart = FALSE),
    list(name = "orm_na_day1", model = orms$po_na_day1, use_coefstart = FALSE),
    list(name = "orm_yde_1col", model = orms$yde_1col, use_coefstart = FALSE),
    list(name = "orm_yde_all", model = orms$yde_all, use_coefstart = FALSE),
    list(name = "vglm_po_csF", model = vglms$po, use_coefstart = FALSE),
    list(name = "vglm_po_csT", model = vglms$po, use_coefstart = TRUE),
    list(name = "vglm_ppo_csT", model = vglms$ppo_tx, use_coefstart = TRUE)
  )

  for (cs in cases) {
    m <- cs$model
    refit_data <- mostr:::markov_model_refit_data(m)
    fw_list <- withr::with_seed(
      500L,
      mostr:::generate_fwb_bootstrap_weights(refit_data, id_var = "id", n_boot = 2L)
    )
    fw <- fw_list[[1L]]

    refitter <- mostr:::prepare_fwb_refitter(
      m,
      refit_data = refit_data,
      use_coefstart = cs$use_coefstart
    )
    expect_s3_class(refitter, "mostr_fwb_refitter")

    m_direct <- mostr:::run_fwb_refit(refitter, fw, m)
    boot_data <- mostr:::materialize_fwb_bootstrap_sample(fw, refit_data, "id")
    boot_data$.mostr_fit_weight <- boot_data$fwb_weight
    m_update <- withr::with_options(
      list(datadist = NULL),
      mostr:::update_bootstrap_model(
        m,
        boot_data,
        fit_weights = boot_data$fwb_weight,
        coefstart = if (cs$use_coefstart) stats::coef(m) else NULL,
        drop_coefstart = !cs$use_coefstart
      )
    )

    expect_lte(
      max(abs(stats::coef(m_direct) - stats::coef(m_update))),
      1e-12,
      label = paste(cs$name, "coef")
    )
    expect_lte(
      max(abs(mostr:::model_gamma_matrix(m_direct) - mostr:::model_gamma_matrix(m_update))),
      1e-12,
      label = paste(cs$name, "gamma")
    )
    settings <- mostr:::resolve_markov_settings(m)
    s_direct <- perf_with_compiled(mostr:::predict_markov_sops(m_direct, prof, 1:3, settings))
    s_update <- perf_with_compiled(mostr:::predict_markov_sops(m_update, prof, 1:3, settings))
    expect_lte(max(abs(s_direct - s_update)), 1e-12, label = paste(cs$name, "sops"))
  }

  # Named numeric vector weights and fallback path when refitter = NULL.
  refit_data <- mostr:::markov_model_refit_data(orms$po_disc)
  fw_df <- withr::with_seed(
    501L,
    mostr:::generate_fwb_bootstrap_weights(refit_data, id_var = "id", n_boot = 1L)[[1L]]
  )
  fw_vec <- stats::setNames(fw_df$fwb_weight, as.character(fw_df$original_id))
  refitter <- mostr:::prepare_fwb_refitter(orms$po_disc, refit_data = refit_data)
  m_vec <- mostr:::run_fwb_refit(refitter, fw_vec, orms$po_disc)
  m_fb <- mostr:::run_fwb_refit(NULL, fw_df, orms$po_disc)
  expect_lte(max(abs(stats::coef(m_vec) - stats::coef(m_fb))), 1e-12)
})

# ==============================================================================
# 9. Edge cases: time_map / baseline_time / admission-only states, ratio 0/0,
#    crossed-threshold error parity, interpolate_sops() on multi-draw objects
# ==============================================================================

test_that("edge case: time_map, baseline_time 0/NULL, target_times, admission-only screening states", {
  skip_on_cran()

  # State 3 occurs only as a starting state at visit 1, never as an outcome.
  d <- perf_panel_data()
  d$y[d$y == 3L] <- 2L
  later <- d$time != 1L
  d$yprev <- factor(as.character(d$yprev), levels = c("1", "2", "3"))
  d$yprev[later & d$yprev == "3"] <- "2"
  first <- d$time == 1L
  d$yprev[first & d$id %% 4L == 0L] <- "3"
  d$visit <- factor(d$time, levels = 1:5)

  m_adm <- mostm(
    ordered(y) ~ yprev + visit + tx + marker,
    data = d,
    id_var = "id",
    time_var = "visit",
    first_followup_time = "1",
    absorb = "4",
    engine = "orm"
  )
  expect_false("3" %in% as.character(mostr:::resolve_markov_settings(m_adm)$y_levels))

  tmap <- c("1" = 3, "2" = 7, "3" = 14, "4" = 28)
  vis <- factor(1:4, levels = 1:5)
  prof_adm <- d[d$visit == "1", , drop = FALSE][1:12, , drop = FALSE]

  for (bt in list(0, NULL)) {
    tgt <- if (is.null(bt)) c(3, 10, 21, 28) else c(0, 5, 14, 28)
    lbl_bt <- if (is.null(bt)) "bt=NULL" else "bt=0"
    ss <- if (is.null(bt)) {
      list(good = c("1", "2"), absorbed = "4")
    } else {
      list(scr = "3", alive = c("1", "2", "3"))
    }

    perf_expect_parity(
      perf_with_compiled(avg_state_time(m_adm, newdata = prof_adm, times = vis, time_map = tmap, target_times = tgt, baseline_time = bt, state_sets = ss, ci = FALSE)),
      perf_with_r_engine(avg_state_time(m_adm, newdata = prof_adm, times = vis, time_map = tmap, target_times = tgt, baseline_time = bt, state_sets = ss, ci = FALSE)),
      label = paste("adm avg_state_time", lbl_bt)
    )
    perf_expect_parity(
      perf_with_compiled(state_time(m_adm, newdata = prof_adm, times = vis, time_map = tmap, target_times = tgt, baseline_time = bt, state_sets = ss, ci = FALSE)),
      perf_with_r_engine(state_time(m_adm, newdata = prof_adm, times = vis, time_map = tmap, target_times = tgt, baseline_time = bt, state_sets = ss, ci = FALSE)),
      label = paste("adm state_time", lbl_bt)
    )
    perf_expect_parity(
      perf_with_compiled(avg_comparisons(m_adm, newdata = prof_adm, variables = list(tx = c(0, 1)), times = vis, time_map = tmap, target_times = tgt, baseline_time = bt, estimand = "time_in_state", state_sets = ss, ci = FALSE)),
      perf_with_r_engine(avg_comparisons(m_adm, newdata = prof_adm, variables = list(tx = c(0, 1)), times = vis, time_map = tmap, target_times = tgt, baseline_time = bt, estimand = "time_in_state", state_sets = ss, ci = FALSE)),
      label = paste("adm avg_comparisons tis", lbl_bt)
    )
    perf_expect_parity(
      perf_with_compiled(avg_comparisons(m_adm, newdata = prof_adm, variables = list(tx = c(0, 1)), times = vis, time_map = tmap, target_times = tgt, baseline_time = bt, estimand = "time_benefit", ci = FALSE)),
      perf_with_r_engine(avg_comparisons(m_adm, newdata = prof_adm, variables = list(tx = c(0, 1)), times = vis, time_map = tmap, target_times = tgt, baseline_time = bt, estimand = "time_benefit", ci = FALSE)),
      label = paste("adm avg_comparisons tb", lbl_bt)
    )

    ast_obj <- avg_state_time(m_adm, newdata = prof_adm, times = vis, time_map = tmap, target_times = tgt, baseline_time = bt, state_sets = ss, ci = FALSE)
    perf_expect_parity(
      perf_with_compiled(inferences(ast_obj, method = "mvn", n_draws = 8L, seed = 401L)),
      perf_with_r_engine(inferences(ast_obj, method = "mvn", n_draws = 8L, seed = 401L)),
      label = paste("adm mvn avg_state_time", lbl_bt)
    )
  }
})

test_that("edge case: ratio 0/0 undefined-draw warnings match between compiled and pure-R", {
  skip_on_cran()

  # 1) Direct compute_ci_from_draws() parity on ratio draws with x/0 = Inf and 0/0 = NaN.
  withr::local_seed(410L)
  B <- 40L
  lo <- stats::rlnorm(B, log(0.01), 0.5)
  hi <- stats::rlnorm(B, log(0.02), 0.5)
  lo[1:6] <- 0
  hi[1:3] <- 0
  draws <- rbind(
    data.frame(draw_id = seq_len(B), time = 1, tx = 0, estimate = lo),
    data.frame(draw_id = seq_len(B), time = 1, tx = 1, estimate = hi)
  )
  ratio <- mostr:::compare_counterfactual_levels(
    draws,
    "estimate",
    c("draw_id", "time", "tx"),
    list(tx = c(0, 1)),
    "ratio"
  )
  w_ci_c <- character()
  ci_comp <- withCallingHandlers(
    perf_with_compiled(mostr:::compute_ci_from_draws(ratio, c("time", "contrast"))),
    warning = function(w) {
      w_ci_c <<- c(w_ci_c, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  w_ci_r <- character()
  ci_ref <- withCallingHandlers(
    perf_with_r_engine(mostr:::compute_ci_from_draws(ratio, c("time", "contrast"))),
    warning = function(w) {
      w_ci_r <<- c(w_ci_r, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(length(w_ci_c) >= 1L)
  expect_match(w_ci_c[1L], "3 of 40")
  expect_identical(w_ci_c, w_ci_r)
  perf_expect_parity(ci_comp, ci_ref, label = "ratio 0/0 compute_ci_from_draws")

  # 2) End-to-end avg_comparisons(comparison = "ratio") on an admission-only
  #    screening state over post-baseline days [3, 14] where occupancy is exact 0.
  d <- perf_panel_data()
  d$y[d$y == 3L] <- 2L
  later <- d$time != 1L
  d$yprev <- factor(as.character(d$yprev), levels = c("1", "2", "3"))
  d$yprev[later & d$yprev == "3"] <- "2"
  first <- d$time == 1L
  d$yprev[first & d$id %% 4L == 0L] <- "3"
  d$visit <- factor(d$time, levels = 1:5)
  m_adm <- mostm(
    ordered(y) ~ yprev + visit + tx + marker,
    data = d,
    id_var = "id",
    time_var = "visit",
    first_followup_time = "1",
    absorb = "4",
    engine = "orm"
  )
  tmap <- c("1" = 3, "2" = 7, "3" = 14)
  vis <- factor(1:3, levels = 1:5)
  prof_adm <- d[d$visit == "1", , drop = FALSE][1:8, , drop = FALSE]

  cmp_obj <- avg_comparisons(
    m_adm,
    newdata = prof_adm,
    variables = list(tx = c(0, 1)),
    times = vis,
    time_map = tmap,
    target_times = c(3, 7, 14),
    baseline_time = 0,
    estimand = "time_in_state",
    comparison = "ratio",
    state_sets = list(scr = "3", alive = c("1", "2", "3")),
    ci = FALSE
  )
  expect_true(is.nan(cmp_obj$estimate[cmp_obj$state_set == "scr"]))
  expect_true(is.finite(cmp_obj$estimate[cmp_obj$state_set == "alive"]))

  w_comp <- character()
  res_comp <- withCallingHandlers(
    perf_with_compiled(inferences(cmp_obj, method = "mvn", n_draws = 8L, seed = 411L)),
    warning = function(w) {
      w_comp <<- c(w_comp, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  w_ref <- character()
  res_ref <- withCallingHandlers(
    perf_with_r_engine(inferences(cmp_obj, method = "mvn", n_draws = 8L, seed = 411L)),
    warning = function(w) {
      w_ref <<- c(w_ref, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  expect_true(length(w_comp) >= 1L)
  expect_identical(w_comp, w_ref)
  perf_expect_parity(res_comp, res_ref, label = "ratio 0/0 mvn end-to-end")
})

test_that("edge case: crossed-threshold error class and message parity (with deduped profiles)", {
  skip_on_cran()
  skip_if_not_installed("VGAM")

  d <- perf_panel_data()
  d$score <- withr::with_seed(1L, stats::rnorm(nrow(d)))
  m_cross <- mostm(
    ordered(y) ~ time + tx + score + yprev,
    family = VGAM::cumulative(reverse = TRUE, parallel = FALSE ~ score),
    data = d,
    first_followup_time = 1,
    id_var = "id",
    absorb = "4",
    engine = "vglm"
  )
  # Include duplicate crossing rows so profile deduplication must retry cleanly
  # and still report the exact un-deduplicated profile count.
  prof_cross <- d[d$time == 1L, , drop = FALSE][c(1L, 2L, 1L, 3L), , drop = FALSE]
  prof_cross$score <- c(0, -25, 0, -25)
  prof_cross$id <- seq_len(nrow(prof_cross))

  calls <- list(
    sops = function() sops(m_cross, newdata = prof_cross, times = 1:3, ci = FALSE),
    avg_sops = function() avg_sops(m_cross, newdata = prof_cross, times = 1:3, ci = FALSE),
    state_time = function() state_time(m_cross, newdata = prof_cross, times = 1:3, state_sets = "1", ci = FALSE),
    comparisons = function() comparisons(m_cross, newdata = prof_cross, variables = list(tx = c(0, 1)), times = 1:3, state_sets = "1", ci = FALSE),
    avg_comparisons = function() avg_comparisons(m_cross, newdata = prof_cross, variables = list(tx = c(0, 1)), times = 1:3, state_sets = "1", ci = FALSE)
  )

  for (nm in names(calls)) {
    err_comp <- tryCatch(perf_with_compiled(calls[[nm]]()), error = function(e) e)
    err_ref <- tryCatch(perf_with_r_engine(calls[[nm]]()), error = function(e) e)
    expect_s3_class(err_comp, "mostr_crossed_thresholds")
    expect_s3_class(err_ref, "mostr_crossed_thresholds")
    expect_identical(class(err_comp), class(err_ref), info = nm)
    expect_identical(conditionMessage(err_comp), conditionMessage(err_ref), info = nm)
  }
})

test_that("edge case: interpolate_sops() on multi-draw objects matches pure-R engine", {
  skip_on_cran()
  borms <- perf_borm_fixtures()
  orms <- perf_orm_fixtures()
  prof <- perf_profiles(n = 6L)
  times <- 1:4
  tmap <- c("1" = 2, "2" = 5, "3" = 9, "4" = 14)
  tgt <- c(0, 1, 4, 7, 14)

  # 1) BORM multi-draw avg_sops + sops
  b_avg_comp <- perf_with_compiled(avg_sops(borms$po_o1, newdata = prof, variables = list(tx = c(0, 1)), times = times, n_draws = 10L, seed = 420L, return_draws = TRUE))
  b_avg_ref <- perf_with_r_engine(avg_sops(borms$po_o1, newdata = prof, variables = list(tx = c(0, 1)), times = times, n_draws = 10L, seed = 420L, return_draws = TRUE))
  i_bavg_comp <- perf_with_compiled(interpolate_sops(b_avg_comp, time_map = tmap, target_times = tgt))
  i_bavg_ref <- perf_with_r_engine(interpolate_sops(b_avg_ref, time_map = tmap, target_times = tgt))
  perf_expect_parity(i_bavg_comp, i_bavg_ref, label = "interpolate borm avg_sops")

  # Probabilities sum to 1 at every (draw, tx, time)
  dr <- get_draws(i_bavg_comp)
  val_col <- if ("estimate" %in% names(dr)) "estimate" else "draw"
  sums <- stats::aggregate(dr[[val_col]], by = list(dr$draw_id, dr$tx, dr$time), FUN = sum)
  expect_lte(max(abs(sums$x - 1)), 1e-12)

  b_ind_comp <- perf_with_compiled(sops(borms$po_o1, newdata = prof[1:3, , drop = FALSE], times = times, n_draws = 8L, seed = 421L, return_draws = TRUE))
  b_ind_ref <- perf_with_r_engine(sops(borms$po_o1, newdata = prof[1:3, , drop = FALSE], times = times, n_draws = 8L, seed = 421L, return_draws = TRUE))
  perf_expect_parity(
    perf_with_compiled(interpolate_sops(b_ind_comp, time_map = tmap, target_times = tgt)),
    perf_with_r_engine(interpolate_sops(b_ind_ref, time_map = tmap, target_times = tgt)),
    label = "interpolate borm sops"
  )

  # 2) MVN multi-draw avg_sops
  m_avg <- avg_sops(orms$po_disc, newdata = prof, variables = list(tx = c(0, 1)), times = times, ci = FALSE)
  mvn_comp <- perf_with_compiled(inferences(m_avg, method = "mvn", n_draws = 10L, seed = 422L, return_draws = TRUE))
  mvn_ref <- perf_with_r_engine(inferences(m_avg, method = "mvn", n_draws = 10L, seed = 422L, return_draws = TRUE))
  perf_expect_parity(
    perf_with_compiled(interpolate_sops(mvn_comp, time_map = tmap, target_times = tgt)),
    perf_with_r_engine(interpolate_sops(mvn_ref, time_map = tmap, target_times = tgt)),
    label = "interpolate mvn avg_sops"
  )
})
