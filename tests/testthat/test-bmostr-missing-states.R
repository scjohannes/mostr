# Tests for Stage 3: intermittent missingness, `Ocens()`, sparse schedules
# (`N_obs == 0`), and joint Bayesian `start_states` / `start_formula` on
# `engine = "bmostr"` (pure-Stan mega-vectorized A3 hybrid HMM).

# Deterministic synthetic dataset (zero RNG) for CRAN-safe tests and
# `stanli::log_prob_grad()` exactness proofs.
make_bmostr_missing_det_data <- function(
  n_pat = 24L,
  n_times = 4L,
  with_ocens = FALSE,
  sparse_n_obs_zero = FALSE,
  with_missing_start = FALSE
) {
  rows <- vector("list", n_pat)
  centers <- paste0("C", ((seq_len(n_pat) - 1L) %% 4L) + 1L)
  diags <- paste0("D", ((seq_len(n_pat) - 1L) %% 4L) + 1L)
  sites <- paste0("S", ((seq_len(n_pat) - 1L) %% 2L) + 1L)
  # 4 states: 1, 2, 3 (non-absorbing), 4 (absorbing).
  # Patterns ensure every state 1..4 is observed exactly and every non-absorbing
  # state 1..3 appears as yprev.
  patterns <- list(
    c(1L, 1L, 2L, 2L),
    c(1L, 2L, 2L, 3L),
    c(2L, 2L, 3L, 4L),
    c(2L, 3L, 3L, 2L),
    c(3L, 2L, 1L, 1L),
    c(3L, 3L, 4L, NA_integer_),
    c(1L, 2L, 4L, NA_integer_),
    c(2L, 1L, 2L, 3L)
  )
  y0_base <- c(1L, 2L, 2L, 3L, 3L, 2L, 1L, 3L)

  for (i in seq_len(n_pat)) {
    k <- ((i - 1L) %% length(patterns)) + 1L
    ys <- patterns[[k]][seq_len(n_times)]
    y0 <- y0_base[k]
    yprev <- c(y0, ys[-n_times])
    keep <- !is.na(ys)
    t_vec <- seq_len(n_times)[keep]
    y_vec <- ys[keep]
    yp_vec <- yprev[keep]
    lo_vec <- y_vec
    hi_vec <- y_vec

    if (sparse_n_obs_zero) {
      # Make odd visits unobserved so EVERY visit touches an unobserved state
      # (zero fully observed transitions: N_obs == 0!).
      for (pos in seq_along(t_vec)) {
        if ((t_vec[pos] %% 2L) == 1L && pos < length(t_vec)) {
          y_vec[pos] <- NA_integer_
          lo_vec[pos] <- NA_integer_
          hi_vec[pos] <- NA_integer_
          yp_vec[pos + 1L] <- NA_integer_
        }
      }
      # If last visit is odd (e.g. death at t=3), also mask t=2 so t=3 is a stretch.
      if (length(t_vec) == 3L) {
        y_vec[2L] <- NA_integer_
        lo_vec[2L] <- NA_integer_
        hi_vec[2L] <- NA_integer_
        yp_vec[3L] <- NA_integer_
      }
    } else {
      # Intermittent NA on visit 2 for patients 1, 5, 9, ...
      if ((i %% 4L) == 1L && length(t_vec) >= 3L) {
        y_vec[2L] <- NA_integer_
        lo_vec[2L] <- NA_integer_
        hi_vec[2L] <- NA_integer_
        yp_vec[3L] <- NA_integer_
      }
      # Trailing NA (should be trimmed without bias) on patients 2, 10, ...
      if ((i %% 8L) == 2L && length(t_vec) >= 4L) {
        y_vec[4L] <- NA_integer_
        lo_vec[4L] <- NA_integer_
        hi_vec[4L] <- NA_integer_
      }
      # Ocens(lo, hi) multi-state interval on visit 2 for patients 3, 7, 11, ...
      if (with_ocens && (i %% 4L) == 3L && length(t_vec) >= 3L) {
        lo_vec[2L] <- 1L
        hi_vec[2L] <- 2L
        yp_vec[3L] <- NA_integer_
      }
    }

    if (with_missing_start && (i %% 4L) == 0L) {
      yp_vec[1L] <- NA_integer_
    }

    rows[[i]] <- data.frame(
      id = i,
      time = t_vec,
      y = y_vec,
      lo = lo_vec,
      hi = hi_vec,
      yprev = yp_vec,
      tx = as.integer(i > (n_pat / 2L)),
      x = ((i - 1L) %% 8L - 3.5) / 2.5,
      site = factor(sites[i], levels = c("S1", "S2")),
      center = factor(centers[i], levels = paste0("C", 1:4)),
      diag = factor(diags[i], levels = paste0("D", 1:4)),
      stringsAsFactors = FALSE
    )
  }
  df <- do.call(rbind, rows)
  df$yprev <- factor(df$yprev, levels = c("1", "2", "3"))
  rownames(df) <- NULL
  df
}

# =============================================================================
# 1. Fast Zero-RNG CRAN-Safe Unit Tests (no `stanli` loaded!)
# =============================================================================

test_that("default_priors() and bmostr_resolve_priors() support start_states and start_formula", {
  dat <- make_bmostr_missing_det_data(n_pat = 12L, with_ocens = TRUE, with_missing_start = TRUE)

  # 1. start_formula = ~ x + site (parametric, zero mgcv overhead on CRAN)
  dp2 <- default_priors(
    Ocens(lo, hi) ~ yprev + time + tx,
    data = dat,
    start_states = c("1", "2", "3"),
    start_formula = ~ x + site
  )
  expect_s3_class(dp2, "mostr_priors")
  expect_true(all(c("intercept_start", "b_start") %in% dp2$class))
  expect_false("sds_start" %in% dp2$class)
  expect_equal(
    attr(dp2, "dirichlet_conc_start_exact"),
    bmostr_default_dirichlet_conc(3L),
    tolerance = 1e-15
  )
  expect_equal(dp2$coef[dp2$class == "b_start"], c("x", "siteS2"))
  expect_true(all(dp2$prior[dp2$class == "b_start"] == "normal(0, 2.5)"))

  # 2. Per-variable overrides & validation via bmostr_resolve_priors()
  res <- bmostr_resolve_priors(
    user_prior = list(
      intercept_start = "dirichlet(1)",
      b_start = c(x = "normal(0, 1)", default = "normal(0, 3)")
    ),
    defaults = dp2
  )
  expect_equal(res$table$prior[res$table$class == "intercept_start"], "dirichlet(1)")
  expect_equal(res$table$prior[res$table$class == "b_start" & res$table$coef == "x"], "normal(0, 1)")
  expect_equal(res$table$prior[res$table$class == "b_start" & res$table$coef == "siteS2"], "normal(0, 3)")

  # 3. Refusals: start_formula without start_states, typo in b_start, flat on intercept_start
  expect_error(
    default_priors(ordered(y) ~ yprev + time + tx, data = dat, start_formula = ~ x),
    class = "mostr_error",
    regexp = "start_states"
  )
  expect_error(
    bmostr_resolve_priors(list(b_start = c(bogus = "normal(0, 1)")), dp2),
    class = "mostr_error",
    regexp = "Unknown parameter"
  )
  expect_error(
    bmostr_resolve_priors(list(intercept_start = "flat"), dp2),
    class = "mostr_error",
    regexp = "flat"
  )
})

test_that("default_priors() and bmostr_resolve_priors() handle smooth start_formula and sparse N_obs == 0", {
  skip_on_cran() # Builds mgcv smooths (> 1s); parametric default_priors() check above runs on CRAN.
  dat <- make_bmostr_missing_det_data(with_ocens = TRUE, with_missing_start = TRUE)

  # 1. start_formula = ~ 1 with transition s(time) + non_po + RE
  dp1 <- default_priors(
    ordered(y) ~ yprev + s(time, k = 4) + tx + (1 | center),
    data = dat,
    non_po = ~ tx,
    start_states = c("1", "2", "3"),
    start_formula = ~ 1
  )
  expect_s3_class(dp1, "mostr_priors")
  expect_true("intercept_start" %in% dp1$class)
  expect_false("b_start" %in% dp1$class)
  expect_false("sds_start" %in% dp1$class)

  # 2. start_formula = ~ s(x, k = 4) + site
  dp3 <- default_priors(
    Ocens(lo, hi) ~ yprev + time + tx,
    data = dat,
    start_states = c("1", "2", "3"),
    start_formula = ~ s(x, k = 4) + site
  )
  expect_true(all(c("intercept_start", "b_start", "sds_start") %in% dp3$class))
  expect_equal(dp3$coef[dp3$class == "sds_start"], "s(x, k = 4)")
  expect_equal(dp3$prior[dp3$class == "sds_start"], "exponential(1)")

  # 3. Sparse N_obs == 0 data works in default_priors()
  dat_sp <- make_bmostr_missing_det_data(sparse_n_obs_zero = TRUE, with_missing_start = TRUE)
  dp_sp <- default_priors(
    ordered(y) ~ yprev + time + tx,
    data = dat_sp,
    start_states = c("1", "2", "3"),
    start_formula = ~ x
  )
  expect_true(all(c("intercept", "b_yprev", "b", "intercept_start", "b_start") %in% dp_sp$class))

  # 4. Smooth start override & flat refusal on sds_start
  res <- bmostr_resolve_priors(
    user_prior = list(
      intercept_start = "dirichlet(1)",
      b_start = c(`s(x, k = 4).lin` = "normal(0, 1)", default = "normal(0, 3)"),
      sds_start = "half_normal(0, 0.5)"
    ),
    defaults = dp3
  )
  expect_equal(res$table$prior[res$table$class == "b_start" & res$table$coef == "s(x, k = 4).lin"], "normal(0, 1)")
  expect_equal(res$table$prior[res$table$class == "sds_start"], "half_normal(0, 0.5)")
  expect_error(
    bmostr_resolve_priors(list(sds_start = "flat"), dp3),
    class = "mostr_error",
    regexp = "flat"
  )
})

build_bmostr_a3_spec_helper <- function(
  fml, dat, non_po = NULL, absorb = "4",
  start_states = NULL, start_formula = ~1,
  sample_prior = "no", compress = TRUE
) {
  ranges <- mostm_state_ranges(fml, dat, engine = "bmostr")
  st_spec <- validate_mostm_start_states(
    start_states = start_states,
    start_formula = start_formula,
    start_formula_supplied = !identical(start_formula, ~1),
    engine = "bmostr",
    missing_states = "average",
    ranges = ranges,
    data = dat,
    fitted_rows = seq_len(nrow(dat)),
    absorb = absorb,
    id_var = "id",
    time_var = "time",
    p_var = "yprev"
  )
  setup <- list(
    formula = fml,
    data = dat,
    dots = list(),
    subset_rows = NULL,
    prior_weight_column = NULL,
    eval_env = environment()
  )
  path <- list(
    id_var = "id",
    time_var = "time",
    p_var = "yprev",
    absorb = absorb,
    start_states = if (!is.null(st_spec)) st_spec$start_pos,
    start_spec = st_spec
  )
  bmostr_prepare_path_spec(
    setup = setup,
    ranges = ranges,
    path = path,
    non_po = non_po,
    p_var = "yprev",
    sample_prior = sample_prior,
    compress = compress,
    warn_small_j = FALSE
  )
}

test_that("A3 Stan code generation produces probability-space hybrid HMM on CRAN", {
  dat_full <- make_bmostr_missing_det_data(n_pat = 12L, with_ocens = TRUE, with_missing_start = TRUE)
  p_compact <- build_bmostr_a3_spec_helper(
    Ocens(lo, hi) ~ yprev + time + tx + (1 | center),
    dat_full,
    start_states = c("1", "2", "3"),
    start_formula = ~ x
  )
  code_compact <- p_compact$stan_spec$stan_code
  expect_true(p_compact$a3$additive)
  expect_match(code_compact, "vector\\[N_ex\\] p_ex;")
  expect_match(code_compact, "matrix\\[N_rg, K\\] P_rg;")
  expect_match(code_compact, "matrix\\[N_mix, S_start\\] w_start_mix;")
  expect_match(code_compact, "vector\\[T_str\\] re_step =")
  # Zero exp() or inv_logit() inside the stretch forward recursion loop!
  loop_body <- sub("^.*real lp_stretches = 0\\.0;", "", code_compact)
  expect_false(grepl("inv_logit|exp\\(", loop_body))
})

test_that("A3 Stan code generation covers s(), double-bar REs, yprev*tx, N_obs==0, start_formula s(), sample_prior='only'", {
  skip_on_cran() # Builds multiple mgcv smooths (> 2s); compact A3 check above runs on CRAN.

  # A. Full feature mix: Ocens + s(time) + non_po + (1|center) + (1+tx||diag) + start_formula = ~ s(x, k=4) + site
  dat_full <- make_bmostr_missing_det_data(with_ocens = TRUE, with_missing_start = TRUE)
  p_full <- build_bmostr_a3_spec_helper(
    Ocens(lo, hi) ~ yprev + s(time, k = 4) + tx + (1 | center) + (1 + tx || diag),
    dat_full,
    non_po = ~ tx,
    start_states = c("1", "2", "3"),
    start_formula = ~ s(x, k = 4) + site
  )
  code_full <- p_full$stan_spec$stan_code
  expect_true(p_full$a3$additive)
  expect_match(code_full, "vector\\[N_ex\\] p_ex;")
  expect_match(code_full, "matrix\\[N_rg, K\\] P_rg;")
  expect_match(code_full, "matrix\\[N_mix, S_start\\] w_start_mix;")
  expect_match(code_full, "vector\\[T_str\\] re_step =")
  expect_match(code_full, "tau_s_start1")
  # Zero exp() or inv_logit() inside the stretch forward recursion loop!
  loop_body <- sub("^.*real lp_stretches = 0\\.0;", "", code_full)
  expect_false(grepl("inv_logit|exp\\(", loop_body))

  # B. Non-additive yprev * tx interaction
  dat_plain <- make_bmostr_missing_det_data(with_ocens = FALSE, with_missing_start = FALSE)
  p_int <- build_bmostr_a3_spec_helper(
    ordered(y) ~ yprev * tx + time,
    dat_plain
  )
  expect_false(p_int$a3$additive)
  expect_false(grepl("X_prev_u", p_int$stan_spec$stan_code))
  expect_match(p_int$stan_spec$stan_code, "eta_gap\\[ex_gap_row\\]")

  # C. Sparse N_obs == 0
  dat_sp <- make_bmostr_missing_det_data(sparse_n_obs_zero = TRUE, with_missing_start = TRUE)
  p_sp <- build_bmostr_a3_spec_helper(
    ordered(y) ~ yprev + time + tx + (1 | id),
    dat_sp,
    start_states = c("1", "2", "3"),
    start_formula = ~ 1
  )
  expect_equal(p_sp$stan_spec$n_obs, 0L)
  expect_false(grepl("N_obs", p_sp$stan_spec$stan_code))
  expect_match(p_sp$stan_spec$stan_code, "dot_product\\(start_counts, log\\(pi_start\\)\\)")

  # D. sample_prior = "only" omits both transition and start likelihoods
  p_pr <- build_bmostr_a3_spec_helper(
    Ocens(lo, hi) ~ yprev + s(time, k = 4) + tx + (1 | center),
    dat_full,
    non_po = ~ tx,
    start_states = c("1", "2", "3"),
    start_formula = ~ s(x, k = 4),
    sample_prior = "only"
  )
  expect_false(grepl("lp_stretches", p_pr$stan_spec$stan_code))
  expect_false(grepl("eta_obs", p_pr$stan_spec$stan_code))
  expect_false(grepl("eta_sr", p_pr$stan_spec$stan_code))
  expect_match(p_pr$stan_spec$stan_code, "pi_start ~ dirichlet")
})

# =============================================================================
# 2. Live `stanli` Exactness Proof vs Plain-R `expand.grid()` Oracle (< 1e-11)
# =============================================================================

# Completely independent plain-R log-posterior evaluator (priors + observed
# transitions + brute-force `expand.grid()` stretches + starting-state model).
oracle_bmostr_path_log_posterior <- function(prep, par) {
  spec <- prep$design
  re_spec <- prep$re_spec
  stan_spec <- prep$stan_spec
  part <- stan_spec$part
  K <- prep$K
  M <- prep$M
  G <- prep$G
  kmid <- prep$kmid
  p_loc <- spec$p_loc
  x_center <- stan_spec$x_center
  prior_tbl <- prep$priors_res$table
  prior_parsed <- prep$priors_res$parsed

  lp <- 0.0

  eval_prior_1d <- function(val, pr, positive = FALSE) {
    if (pr$dist == "flat") return(0.0)
    if (pr$dist == "normal") {
      return(stats::dnorm(val, pr$args[1L], pr$args[2L], log = TRUE))
    }
    if (pr$dist == "half_normal") {
      return(stats::dnorm(val, 0, pr$args[2L], log = TRUE))
    }
    if (pr$dist == "student_t") {
      return(stats::dt((val - pr$args[2L]) / pr$args[3L], df = pr$args[1L], log = TRUE) - log(pr$args[3L]))
    }
    if (pr$dist == "exponential") {
      return(stats::dexp(val, rate = pr$args[1L], log = TRUE))
    }
    stop("unexpected prior")
  }
  get_pr <- function(cls, nm) {
    prior_parsed[[which(prior_tbl$class == cls & prior_tbl$coef == nm)]]
  }

  # --- Transition priors & parameter reconstruction ---
  pi_base <- par$pi_base
  int_pr <- get_pr("intercept", "(Intercept)")
  lp <- lp + sum((int_pr$args[1L] - 1) * log(pi_base))
  cum_low <- cumsum(pi_base)
  S_surv <- vapply(seq_len(M), function(m) sum(pi_base[(m + 1L):K]), numeric(1))
  alpha_c <- log(S_surv[kmid]) - log(cum_low[kmid])
  delta <- if (G > 0L) {
    vapply(seq_len(G), function(g) {
      log(log1p(pi_base[g + 1L] / S_surv[g + 1L]) + log1p(pi_base[g + 1L] / cum_low[g]))
    }, numeric(1))
  } else {
    numeric(0)
  }

  beta <- numeric(p_loc)
  if (length(part$unpen_cols) > 0L) {
    beta[part$unpen_cols] <- par$beta_u
    alpha_mid <- alpha_c - sum(x_center * par$beta_u)
    for (pi_i in seq_along(part$unpen_cols)) {
      orig_c <- part$unpen_cols[pi_i]
      cls_i <- if (orig_c %in% part$yprev_cols) "b_yprev" else "b"
      lp <- lp + eval_prior_1d(par$beta_u[pi_i], get_pr(cls_i, spec$loc_names[orig_c]))
    }
  } else {
    alpha_mid <- alpha_c
  }

  for (s in seq_along(part$smooth_blocks)) {
    sb <- part$smooth_blocks[[s]]
    zs <- par[[paste0("z_s", s)]]
    ts <- par[[paste0("tau_s", s)]]
    beta[sb$cols] <- ts * zs
    lp <- lp + sum(stats::dnorm(zs, 0, 1, log = TRUE))
    lp <- lp + eval_prior_1d(ts, get_pr("sds", sb$term_label), positive = TRUE)
  }

  gamma_vec <- numeric(0)
  for (t_idx in seq_along(stan_spec$npo_chol)) {
    nc <- stan_spec$npo_chol[[t_idx]]
    Zt <- par[[paste0("Z_npo_", t_idx)]]
    tt <- par[[paste0("tau_npo_", t_idx)]]
    Wt <- if (isTRUE(nc$is_2d)) {
      tt * (nc$L_time %*% Zt %*% t(nc$L_state))
    } else {
      tt * (Zt %*% t(nc$L_state))
    }
    gamma_vec <- c(gamma_vec, as.double(Wt))
    lp <- lp + sum(stats::dnorm(as.double(Zt), 0, 1, log = TRUE))
    lp <- lp + eval_prior_1d(tt, get_pr("sd_non_po", nc$term_label), positive = TRUE)
  }

  re_vecs <- list()
  if (isTRUE(re_spec$has_re)) {
    for (r in seq_along(re_spec$terms)) {
      tm <- re_spec$terms[[r]]
      zr <- par[[paste0("z_re_", r)]]
      sr <- par[[paste0("sd_re_", r)]]
      re_vecs[[r]] <- sr * zr
      lp <- lp + sum(stats::dnorm(zr, 0, 1, log = TRUE))
      lp <- lp + eval_prior_1d(sr, get_pr("sd", tm$label), positive = TRUE)
    }
  }

  theta <- c(alpha_mid, beta, delta, gamma_vec)
  nonpo_ctx <- list(
    theta = theta,
    beta = beta,
    kmid = kmid,
    p_loc = p_loc,
    q_tot = spec$q_tot,
    term_z_start = spec$term_z_start,
    term_z_len = spec$term_z_len,
    term_B_list = spec$term_B_list
  )

  # --- Starting-state priors, recorded-start likelihood, and mix weights ---
  w_start_by_id <- NULL
  if (!is.null(prep$start_prep) && prep$start_prep$S_start >= 2L) {
    sp <- prep$start_prep
    S_st <- sp$S_start
    pi_s <- par$pi_start
    int_s_pr <- get_pr("intercept_start", "(Intercept)")
    lp <- lp + sum((int_s_pr$args[1L] - 1) * log(pi_s))

    if (!isTRUE(sp$has_covariates)) {
      lp <- lp + sum(sp$start_counts * log(pi_s))
      w_full <- numeric(K)
      w_full[sp$start_pos] <- pi_s
      w_start_by_id <- function(id_chr) w_full
    } else {
      Ms <- S_st - 1L
      cum_s <- cumsum(pi_s)
      alpha_sc <- vapply(seq_len(Ms), function(m) log(sum(pi_s[(m + 1L):S_st])) - log(cum_s[m]), numeric(1))
      spart <- sp$start_part
      beta_s <- numeric(sp$start_design$p_loc)
      if (length(spart$unpen_cols) > 0L) {
        beta_s[spart$unpen_cols] <- par$beta_start_u
        alpha_s <- alpha_sc - sum(sp$x_center_start * par$beta_start_u)
        for (pi_i in seq_along(spart$unpen_cols)) {
          oc <- spart$unpen_cols[pi_i]
          lp <- lp + eval_prior_1d(par$beta_start_u[pi_i], get_pr("b_start", sp$start_design$loc_names[oc]))
        }
      } else {
        alpha_s <- alpha_sc
      }
      for (ss in seq_along(spart$smooth_blocks)) {
        sb <- spart$smooth_blocks[[ss]]
        zss <- par[[paste0("z_s_start", ss)]]
        tss <- par[[paste0("tau_s_start", ss)]]
        beta_s[sb$cols] <- tss * zss
        lp <- lp + sum(stats::dnorm(zss, 0, 1, log = TRUE))
        lp <- lp + eval_prior_1d(tss, get_pr("sds_start", sb$term_label), positive = TRUE)
      }
      # Recorded-start cumulative logit likelihood
      eta_sr <- as.numeric(sp$X_start_rec %*% beta_s)
      for (i in seq_len(sp$N_rec)) {
        lp <- lp + log(oracle_cell_prob(alpha_s, eta_sr[i], sp$y_start_rec[i]))
      }
      # Predict mix weights per missing-start patient ID
      w_mix_mat <- matrix(0, nrow = sp$N_mix, ncol = K)
      if (sp$N_mix > 0L) {
        eta_sm <- as.numeric(sp$X_start_mix_u %*% beta_s)
        for (i in seq_len(sp$N_mix)) {
          for (j in seq_len(S_st)) {
            w_mix_mat[i, sp$start_pos[j]] <- oracle_cell_prob(alpha_s, eta_sm[i], j)
          }
        }
      }
      w_start_by_id <- function(id_chr) w_mix_mat[sp$miss_id_to_mix[[id_chr]], ]
    }
  }

  # --- Block 1: Observed transitions ---
  n_obs <- length(prep$y_obs_int)
  if (n_obs > 0L) {
    re_obs_off <- numeric(n_obs)
    if (isTRUE(re_spec$has_re)) {
      for (r in seq_along(re_spec$terms)) {
        tm <- re_spec$terms[[r]]
        keys <- bmostr_re_group_keys(prep$fit_data, tm$group_vars)
        lid <- match(keys, tm$levels)
        sv <- if (isTRUE(tm$is_intercept)) rep(1.0, n_obs) else bmostr_eval_re_slope(tm, prep$fit_data)
        re_obs_off <- re_obs_off + re_vecs[[r]][lid] * sv
      }
    }
    for (i in seq_len(n_obs)) {
      z_row <- if (spec$q_tot > 0L) prep$Z_npo_obs[i, ] else numeric(0)
      cuts <- oracle_nonpo_cutpoints(
        theta, K, kmid, p_loc, spec$q_tot,
        spec$term_z_start, spec$term_z_len, spec$term_B_list, z_row
      )
      eta <- sum(prep$X_loc_obs[i, ] * beta) + re_obs_off[i]
      lp <- lp + log(oracle_cell_prob(cuts, eta, prep$y_obs_int[i]))
    }
  }

  # --- Block 2: Brute-force `expand.grid()` over EVERY stretch ---
  if (!is.null(prep$plan) && length(prep$plan$stretch_n_steps) > 0L) {
    pl <- prep$plan
    a3 <- prep$a3
    for (s in seq_along(pl$stretch_n_steps)) {
      u0 <- pl$stretch_first_step[s]
      ns <- pl$stretch_n_steps[s]
      idx_u <- u0:(u0 + ns - 1L)
      # Per-step RE shift (constant within stretch for baseline REs)
      step_shifts <- numeric(ns)
      if (isTRUE(re_spec$has_re)) {
        for (r in seq_along(re_spec$terms)) {
          rt <- a3$re_terms_str[[r]]
          sv <- if (isTRUE(rt$is_intercept)) rep(1.0, ns) else rt$step_re_x[idx_u]
          step_shifts <- step_shifts + re_vecs[[r]][rt$step_re_id[idx_u]] * sv
        }
      }
      fp <- pl$stretch_first_prev[s]
      sw <- if (fp == 0L) {
        rep_inst <- match(s, pl$instances$stretch)
        w_start_by_id(as.character(pl$instances$id[rep_inst]))
      } else {
        NULL
      }
      # Exact brute-force enumeration using `oracle_stretch_prob()` (with step_shifts)
      p_str <- oracle_stretch_prob(
        K = K,
        lo = pl$step_lo[idx_u],
        hi = pl$step_hi[idx_u],
        absorb = pl$absorb,
        x_gap = pl$x_gap,
        step_rows = pl$step_rows[idx_u, , drop = FALSE],
        first_row = if (fp > 0L) pl$stretch_first_row[s] else NA_integer_,
        first_prev = if (fp > 0L) fp else NA_integer_,
        x_prev = pl$x_prev,
        start_w = sw,
        shift = step_shifts[1L],
        nonpo = nonpo_ctx,
        z_gap = pl$z_gap,
        first_z_row = if (spec$q_tot > 0L && fp > 0L) pl$stretch_first_z_row[s] else NA_integer_,
        step_z_rows = if (spec$q_tot > 0L) pl$step_z_rows[idx_u, , drop = FALSE] else NULL
      )
      lp <- lp + pl$stretch_weight[s] * log(p_str)
    }
  }

  lp
}

make_random_constrained_par <- function(prep, seed_val) {
  set.seed(seed_val)
  spec <- prep$design
  re_spec <- prep$re_spec
  stan_spec <- prep$stan_spec
  part <- stan_spec$part
  K <- prep$K

  p1 <- stats::runif(K, 0.3, 1.8)
  p1 <- p1 / sum(p1)
  par <- list(pi_base = p1)
  if (length(part$unpen_cols) > 0L) {
    par$beta_u <- stats::rnorm(length(part$unpen_cols), 0, 0.35)
  }
  for (s in seq_along(part$smooth_blocks)) {
    q_s <- length(part$smooth_blocks[[s]]$cols)
    par[[paste0("z_s", s)]] <- stats::rnorm(q_s, 0, 0.35)
    par[[paste0("tau_s", s)]] <- exp(stats::rnorm(1L, -0.5, 0.25))
  }
  for (t_idx in seq_along(stan_spec$npo_chol)) {
    nc <- stan_spec$npo_chol[[t_idx]]
    par[[paste0("Z_npo_", t_idx)]] <- matrix(
      stats::rnorm(nc$q_t * nc$k_s, 0, 0.3),
      nrow = nc$q_t,
      ncol = nc$k_s
    )
    par[[paste0("tau_npo_", t_idx)]] <- exp(stats::rnorm(1L, -0.8, 0.25))
  }
  if (isTRUE(re_spec$has_re)) {
    for (r in seq_along(re_spec$terms)) {
      tm <- re_spec$terms[[r]]
      par[[paste0("z_re_", r)]] <- stats::rnorm(tm$J, 0, 0.35)
      par[[paste0("sd_re_", r)]] <- exp(stats::rnorm(1L, -0.7, 0.25))
    }
  }
  if (!is.null(prep$start_prep) && prep$start_prep$S_start >= 2L) {
    sp <- prep$start_prep
    p2 <- stats::runif(sp$S_start, 0.3, 1.8)
    par$pi_start <- p2 / sum(p2)
    if (isTRUE(sp$has_covariates)) {
      spart <- sp$start_part
      if (length(spart$unpen_cols) > 0L) {
        par$beta_start_u <- stats::rnorm(length(spart$unpen_cols), 0, 0.35)
      }
      for (ss in seq_along(spart$smooth_blocks)) {
        q_ss <- length(spart$smooth_blocks[[ss]]$cols)
        par[[paste0("z_s_start", ss)]] <- stats::rnorm(q_ss, 0, 0.35)
        par[[paste0("tau_s_start", ss)]] <- exp(stats::rnorm(1L, -0.5, 0.25))
      }
    }
  }
  par
}

test_that("stanli::log_prob_grad() matches plain-R expand.grid() oracle to < 1e-11 across all 6 scenarios", {
  skip_on_cran() # Compiles Stan models with stanli.
  skip_if_not_installed("stanli")
  skip_if_not(isTRUE(stanli::stanli_available()), "stanli runtime is not installed")

  check_scenario <- function(
    label, fml, dat, non_po = NULL, absorb = "4",
    start_states = NULL, start_formula = ~1,
    seed_a = 11L, seed_b = 17L
  ) {
    ranges <- mostm_state_ranges(fml, dat, engine = "bmostr")
    st_spec <- validate_mostm_start_states(
      start_states = start_states,
      start_formula = start_formula,
      start_formula_supplied = !identical(start_formula, ~1),
      engine = "bmostr",
      missing_states = "average",
      ranges = ranges,
      data = dat,
      fitted_rows = seq_len(nrow(dat)),
      absorb = absorb,
      id_var = "id",
      time_var = "time",
      p_var = "yprev"
    )
    setup <- list(
      formula = fml,
      data = dat,
      dots = list(),
      subset_rows = NULL,
      prior_weight_column = NULL,
      eval_env = environment()
    )
    path <- list(
      id_var = "id",
      time_var = "time",
      p_var = "yprev",
      absorb = absorb,
      start_states = if (!is.null(st_spec)) st_spec$start_pos,
      start_spec = st_spec
    )
    prep_c <- bmostr_prepare_path_spec(
      setup = setup, ranges = ranges, path = path,
      non_po = non_po, p_var = "yprev", sample_prior = "no",
      compress = TRUE, warn_small_j = FALSE
    )
    prep_u <- bmostr_prepare_path_spec(
      setup = setup, ranges = ranges, path = path,
      non_po = non_po, p_var = "yprev", sample_prior = "no",
      compress = FALSE, warn_small_j = FALSE
    )

    m_c <- stanli::stanli_model(code = prep_c$stan_spec$stan_code, data = prep_c$stan_spec$stan_data, seed = 1L)
    m_u <- stanli::stanli_model(code = prep_u$stan_spec$stan_code, data = prep_u$stan_spec$stan_data, seed = 1L)

    par0 <- make_random_constrained_par(prep_c, seed_a)
    par1 <- make_random_constrained_par(prep_c, seed_b)
    # Hold constrained simplexes & positive SDs equal between par0 and par1 so
    # the unconstrained->constrained Jacobian cancels identically, isolating
    # pure log-posterior parity against the independent expand.grid() oracle.
    for (nm in names(par0)) {
      if (nm %in% c("pi_base", "pi_start") || grepl("^(tau_|sd_re_)", nm)) {
        par1[[nm]] <- par0[[nm]]
      }
    }

    q0 <- stanli::unconstrain(m_c, par0)
    q1 <- stanli::unconstrain(m_c, par1)

    lpg0_c <- stanli::log_prob_grad(m_c, q0)
    lpg1_c <- stanli::log_prob_grad(m_c, q1)
    lpg0_u <- stanli::log_prob_grad(m_u, q0)

    ref_diff <- oracle_bmostr_path_log_posterior(prep_c, par1) -
      oracle_bmostr_path_log_posterior(prep_c, par0)
    stan_diff <- lpg1_c$lp - lpg0_c$lp

    expect_lt(abs(stan_diff - ref_diff), 1e-11)
    expect_lt(abs(lpg0_c$lp - lpg0_u$lp), 1e-11)
    expect_lt(max(abs(lpg0_c$grad - lpg0_u$grad)), 1e-11)
  }

  dat_base <- make_bmostr_missing_det_data(with_ocens = FALSE, with_missing_start = FALSE)
  dat_oc <- make_bmostr_missing_det_data(with_ocens = TRUE, with_missing_start = FALSE)
  dat_sp <- make_bmostr_missing_det_data(sparse_n_obs_zero = TRUE, with_missing_start = FALSE)
  dat_st <- make_bmostr_missing_det_data(with_ocens = TRUE, with_missing_start = TRUE)

  # 1. Pure PO + intermittent NA + absorb
  check_scenario("PO_NA", ordered(y) ~ yprev + time + tx, dat_base)

  # 2. Ocens(lo, hi) + trailing NA trimming
  check_scenario("Ocens", Ocens(lo, hi) ~ yprev + time + tx, dat_oc)

  # 3. N_obs == 0 sparse visits
  check_scenario("N_obs_zero", ordered(y) ~ yprev + time + tx, dat_sp)

  # 4. s(time) + non_po = ~ tx + (1|center) + (1+tx||diag) + (1|id)
  check_scenario(
    "Full_RE_nonpo",
    Ocens(lo, hi) ~ yprev + s(time, k = 4) + tx + (1 | center) + (1 + tx || diag) + (1 | id),
    dat_oc,
    non_po = ~ tx
  )

  # 5. General non-additive yprev * tx interaction
  check_scenario("NonAdditive_yprev_tx", ordered(y) ~ yprev * tx + time, dat_base)

  # 6a. Joint start_states (~ 1)
  check_scenario(
    "Start_1",
    Ocens(lo, hi) ~ yprev + time + tx + (1 | center),
    dat_st,
    start_states = c("1", "2", "3"),
    start_formula = ~ 1
  )

  # 6b. Joint start_states (~ x + site)
  check_scenario(
    "Start_cov",
    Ocens(lo, hi) ~ yprev + s(time, k = 4) + tx + (1 | center),
    dat_st,
    non_po = ~ tx,
    start_states = c("1", "2", "3"),
    start_formula = ~ x + site
  )

  # 6c. Joint start_states (~ s(x, k = 4))
  check_scenario(
    "Start_smooth",
    Ocens(lo, hi) ~ yprev + time + tx,
    dat_st,
    start_states = c("1", "2", "3"),
    start_formula = ~ s(x, k = 4)
  )

  # 7. Nested RE (1 | center / id) + non_po = ~ yprev + tx
  check_scenario(
    "Nested_RE_nonpo_yprev",
    Ocens(lo, hi) ~ yprev + time + tx + (1 | center / id),
    dat_oc,
    non_po = ~ yprev + tx
  )

  # 8. Multiple absorbing states (absorb = c("1", "4"), interior non-absorbing 2:3)
  dat_mabs <- dat_oc
  dat_mabs$lo[dat_mabs$lo == 1L & dat_mabs$hi == 2L] <- 2L
  dat_mabs$hi[dat_mabs$lo == 2L & dat_mabs$hi == 2L & is.na(dat_mabs$y)] <- 3L
  # Keep only rows whose yprev is non-absorbing (2 or 3)
  dat_mabs$yprev[as.character(dat_mabs$yprev) == "1"] <- factor("2", levels = c("1", "2", "3"))
  dat_mabs$yprev <- droplevels(dat_mabs$yprev)
  # Ensure valid stretches after recoding yprev: rebuild clean 2-absorbing deterministic fixture
  rows_ma <- vector("list", 16L)
  ma_pats <- list(
    c(2L, 2L, 3L, 4L), c(2L, 3L, 3L, 1L), c(3L, 2L, 1L, NA_integer_), c(3L, 3L, 4L, NA_integer_),
    c(2L, 3L, 2L, 2L), c(3L, 2L, 2L, 3L), c(2L, 1L, NA_integer_, NA_integer_), c(3L, 4L, NA_integer_, NA_integer_)
  )
  ma_y0 <- c(2L, 2L, 3L, 3L, 2L, 3L, 2L, 3L)
  for (i in seq_len(16L)) {
    k <- ((i - 1L) %% 8L) + 1L
    ys <- ma_pats[[k]]
    keep <- !is.na(ys)
    t_v <- seq_len(4L)[keep]
    y_v <- ys[keep]
    yp_v <- c(ma_y0[k], ys[-4L])[keep]
    lo_v <- y_v
    hi_v <- y_v
    if ((i %% 4L) == 1L && length(t_v) >= 3L) {
      # Ocens(1, 3) includes absorbing state 1 AND non-absorbing 2:3!
      lo_v[2L] <- 1L
      hi_v[2L] <- 3L
      yp_v[3L] <- NA_integer_
    }
    if ((i %% 4L) == 2L && length(t_v) >= 3L) {
      # Plain NA between recorded visits (only non-absorbing 2:3 permitted)
      lo_v[2L] <- NA_integer_
      hi_v[2L] <- NA_integer_
      yp_v[3L] <- NA_integer_
    }
    rows_ma[[i]] <- data.frame(
      id = i, time = t_v, lo = lo_v, hi = hi_v,
      yprev = factor(yp_v, levels = c("2", "3")),
      tx = as.integer(i > 8L),
      stringsAsFactors = FALSE
    )
  }
  dat_ma <- do.call(rbind, rows_ma)
  check_scenario("Multi_absorb", Ocens(lo, hi) ~ yprev + time + tx, dat_ma, absorb = c("1", "4"))
})

# =============================================================================
# 3. Live NUTS End-to-End Integration Tests
# =============================================================================

test_that("Live NUTS Fit 1: Ocens + s(time) + non_po + (1|center) + start_states (~ x) end-to-end", {
  skip_on_cran() # Live NUTS MCMC sampling with stanli.
  skip_if_not_installed("stanli")
  skip_if_not(isTRUE(stanli::stanli_available()), "stanli runtime is not installed")
  skip_if_not_installed("posterior")
  skip_if_not_installed("bayesplot")

  # Simulate 60 patients over 6 days with center RE, intermittent NA, Ocens,
  # and missing starting states correlated with baseline x.
  set.seed(2026L)
  traj <- sim_markov("actt2", n_patients = 60L, times = 1:6, seed = 2026L)
  md <- prepare_markov_data(traj, absorb = 8)
  # Collapse 8 states to 4 states (1=home 1:2, 2=ward 3:4, 3=ICU 5:7, 4=dead 8)
  # for crisp fast NUTS sampling with every state well-populated.
  collapse4 <- function(v) {
    vn <- as.integer(as.character(v))
    ifelse(vn <= 2L, 1L, ifelse(vn <= 4L, 2L, ifelse(vn <= 7L, 3L, 4L)))
  }
  md$y4 <- collapse4(md$y)
  md$yprev4 <- collapse4(md$yprev)
  md <- md[md$yprev4 != 4L, , drop = FALSE]
  md$yprev <- factor(md$yprev4, levels = c("1", "2", "3"))
  md$lo <- md$y4
  md$hi <- md$y4
  ids_u <- unique(md$id)
  pat_center <- stats::setNames(factor(paste0("C", ((seq_along(ids_u) - 1L) %% 4L) + 1L)), ids_u)
  pat_x <- stats::setNames(stats::rnorm(length(ids_u), 0, 1), ids_u)
  md$center <- pat_center[as.character(md$id)]
  md$x <- as.numeric(pat_x[as.character(md$id)])

  # Inject intermittent NA (day 2) on 8 patients, Ocens(1, 2) (day 3) on 8 patients,
  # and missing starting state (yprev = NA on day 1) on 10 patients.
  for (pid in ids_u[1:8]) {
    r2 <- which(md$id == pid & md$time == 2)
    r3 <- which(md$id == pid & md$time == 3)
    if (length(r2) == 1L) {
      md$lo[r2] <- NA_integer_
      md$hi[r2] <- NA_integer_
      if (length(r3) == 1L) md$yprev[r3] <- NA
    }
  }
  for (pid in ids_u[9:16]) {
    r3 <- which(md$id == pid & md$time == 3)
    r4 <- which(md$id == pid & md$time == 4)
    if (length(r3) == 1L && md$y4[r3] %in% c(1L, 2L)) {
      md$lo[r3] <- 1L
      md$hi[r3] <- 2L
      if (length(r4) == 1L) md$yprev[r4] <- NA
    }
  }
  for (pid in ids_u[17:26]) {
    r1 <- which(md$id == pid & md$time == 1)
    if (length(r1) == 1L) md$yprev[r1] <- NA
  }

  fit <- suppressWarnings(mostm(
    Ocens(lo, hi) ~ yprev + s(time, k = 4) + tx + (1 | center),
    data = md,
    non_po = ~ tx,
    id_var = "id",
    absorb = "4",
    start_states = c("1", "2", "3"),
    start_formula = ~ x,
    engine = "bmostr",
    chains = 2L,
    iter_warmup = 150L,
    iter_sampling = 150L,
    parallel_chains = 2L,
    seed = 7L
  ))

  expect_s3_class(fit, "bmostr_fit")
  expect_true(markov_is_path_fit(fit))
  expect_false(is.null(fit$start_model))
  expect_false(is.null(fit$draws_start))

  # Print, summary, coef, vcov
  out_pr <- paste(utils::capture.output(print(fit)), collapse = "\n")
  expect_match(out_pr, "Path likelihood:")
  expect_match(out_pr, "Starting-state model:")
  expect_match(out_pr, "y>=2")
  expect_false(grepl("log_gap_|alpha_mid|delta\\[", out_pr))
  sm <- summary(fit)
  expect_s3_class(sm, "summary.bmostr_fit")
  expect_false(is.null(sm$start_parameters))
  out_sm <- paste(utils::capture.output(print(sm)), collapse = "\n")
  expect_match(out_sm, "Starting-state parameters")
  expect_false(grepl("log_gap_|alpha_mid|delta\\[", out_sm))
  cf_pub <- stats::coef(fit)
  V_pub <- stats::vcov(fit)
  expect_true(all(is.finite(cf_pub)))
  expect_true(all(is.finite(V_pub)))
  expect_true(all(c("y>=2", "y>=3") %in% names(cf_pub)))
  expect_false(any(grepl("log_gap_|alpha_mid|^delta\\[", names(cf_pub))))
  expect_identical(rownames(V_pub), names(cf_pub))
  expect_identical(rownames(sm$coefficients), names(cf_pub))
  pub_dr <- mostr:::bmostr_public_draws_theta(fit)
  expect_equal(cf_pub, apply(pub_dr, 2L, stats::median), tolerance = 1e-14)
  expect_equal(V_pub, stats::cov(pub_dr), tolerance = 1e-14)

  # posterior & bayesplot integration (including start_formula parameters!)
  arr <- as.array(fit)
  pnames <- dimnames(arr)[[3L]]
  expect_true(all(c("pi_start[1]", "pi_start[2]", "pi_start[3]") %in% pnames))
  expect_true(all(c("Intercept_start[y>=2]", "Intercept_start[y>=3]", "b_start[x]") %in% pnames))
  expect_equal(anyDuplicated(pnames), 0L)

  da <- posterior::as_draws_array(fit)
  sd_tbl <- suppressWarnings(posterior::summarise_draws(da[, , c("alpha_mid", "b_start[x]", "pi_start[1]")]))
  expect_equal(nrow(sd_tbl), 3L)
  expect_true(all(is.finite(sd_tbl$mean)))

  np <- bayesplot::nuts_params(fit)
  lp_df <- bayesplot::log_posterior(fit)
  expect_true(is.data.frame(np) && nrow(np) > 0L)
  expect_true(is.data.frame(lp_df) && nrow(lp_df) > 0L)
  p_tr <- bayesplot::mcmc_trace(fit, pars = c("alpha_mid", "b_start[x]", "pi_start[1]"))
  expect_s3_class(p_tr, "ggplot")

  # Fast-path vs pure-R parity (< 1e-12) across sops, avg_sops, avg_state_time,
  # avg_comparisons (stored updated & supplied prior, fitted & marginal RE)!
  with_fast <- function(val, expr) {
    old <- options(mostr.fast_path = val)
    on.exit(options(old), add = TRUE)
    force(expr)
  }

  for (rm in c("fitted", "marginal")) {
    a_fast <- with_fast(TRUE, avg_sops(fit, variables = list(tx = c(0, 1)), times = 1:6, n_draws = 30L, seed = 11L, re_mode = rm, return_draws = TRUE))
    a_slow <- with_fast(FALSE, avg_sops(fit, variables = list(tx = c(0, 1)), times = 1:6, n_draws = 30L, seed = 11L, re_mode = rm, return_draws = TRUE))
    expect_lt(max(abs(a_fast$estimate - a_slow$estimate)), 1e-12)
    expect_lt(max(abs(a_fast$std.error - a_slow$std.error)), 1e-12)

    # Supplied newdata with missing yprev (prior weights)
    nd_new <- data.frame(
      id = c(901L, 902L),
      time = c(1L, 1L),
      yprev = factor(c(NA, "2"), levels = c("1", "2", "3")),
      tx = c(0L, 1L),
      x = c(-0.5, 0.8),
      center = factor(c("C1", "C99"), levels = c("C1", "C2", "C3", "C4", "C99"))
    )
    s_fast <- with_fast(TRUE, sops(fit, newdata = nd_new, times = 1:4, n_draws = 20L, seed = 11L, re_mode = rm))
    s_slow <- with_fast(FALSE, sops(fit, newdata = nd_new, times = 1:4, n_draws = 20L, seed = 11L, re_mode = rm))
    expect_lt(max(abs(s_fast$estimate - s_slow$estimate)), 1e-12)
  }

  # avg_state_time, avg_comparisons, interpolate_sops
  st_res <- avg_state_time(fit, variables = list(tx = c(0, 1)), times = 1:6, state_sets = list(home = "1", dead = "4"), n_draws = 30L, seed = 11L)
  expect_true(all(is.finite(st_res$estimate)))
  cmp_res <- avg_comparisons(fit, variables = list(tx = c(0, 1)), times = 1:6, estimand = "time_benefit", n_draws = 30L, seed = 11L)
  expect_true(all(is.finite(cmp_res$estimate)))

  avg_d <- avg_sops(fit, times = 1:6, n_draws = 30L, seed = 11L, return_draws = TRUE)
  interp <- interpolate_sops(
    avg_d,
    time_map = stats::setNames(c(1, 2, 3, 4, 5, 6), 1:6),
    target_times = c(0, 1.5, 3.5, 6),
    baseline_time = 0
  )
  expect_true(all(is.finite(interp$estimate)))
  t0_sum <- sum(interp$estimate[interp$time == 0])
  expect_equal(t0_sum, 1.0, tolerance = 1e-10)

  # posterior_predict(): zero NAs in attr(yrep, "y"), bayesplot ppc_bars_grouped,
  # supplied newdata with NA yprev, AND LLN parity vs avg_sops()!
  yrep_fit <- posterior_predict(fit, n_draws = 40L, re_mode = "fitted", seed = 11L)
  y_obs <- attr(yrep_fit, "y")
  nd_ppc <- attr(yrep_fit, "newdata")
  expect_true(is.matrix(yrep_fit) && is.integer(yrep_fit))
  expect_false(anyNA(y_obs))
  expect_false(anyNA(yrep_fit))
  expect_equal(length(y_obs), ncol(yrep_fit))
  p_ppc <- bayesplot::ppc_bars_grouped(y_obs, yrep_fit, group = nd_ppc$time)
  expect_s3_class(p_ppc, "ggplot")

  # LLN parity check: simulate 200 draws for both `marginal` (Case C prior) and
  # `fitted` (Case A updated on patients observed at day 6) vs `avg_sops()`/`sops()`.
  st_profs <- markov_validate_starting_profiles(fit)
  st_profs <- drop_markov_internal_columns(st_profs)
  a_marg <- avg_sops(fit, times = 1:6, n_draws = 200L, seed = 11L, re_mode = "marginal")
  yrep_c <- posterior_predict(fit, newdata = st_profs, times = 1:6, n_draws = 200L, re_mode = "marginal", seed = 11L)
  nd_c <- attr(yrep_c, "newdata")
  t6_cols <- which(nd_c$time == 6)
  emp_p_m <- vapply(1:4, function(k) mean(yrep_c[, t6_cols] == k), numeric(1))
  ref_p_m <- a_marg$estimate[a_marg$time == 6]
  expect_lt(max(abs(emp_p_m - ref_p_m)), 0.03)

  yrep_f200 <- posterior_predict(fit, times = 1:6, n_draws = 200L, re_mode = "fitted", seed = 11L)
  nd_f200 <- attr(yrep_f200, "newdata")
  t6_f <- which(nd_f200$time == 6)
  obs_ids_t6 <- as.character(nd_f200$id[t6_f])
  s_fit_all <- sops(fit, times = 1:6, n_draws = 200L, seed = 11L, re_mode = "fitted")
  s_fit_t6 <- s_fit_all[s_fit_all$time == 6 & as.character(s_fit_all$id) %in% obs_ids_t6, , drop = FALSE]
  emp_p_f <- vapply(1:4, function(k) mean(yrep_f200[, t6_f] == k), numeric(1))
  ref_p_f <- vapply(as.character(1:4), function(k) mean(s_fit_t6$estimate[s_fit_t6$state == k]), numeric(1))
  expect_lt(max(abs(emp_p_f - ref_p_f)), 0.03)
})

test_that("Live NUTS Fit 2: (1|id) + N_obs==0 sparse schedule + sample_prior='only'", {
  skip_on_cran() # Live NUTS MCMC sampling with stanli.
  skip_if_not_installed("stanli")
  skip_if_not(isTRUE(stanli::stanli_available()), "stanli runtime is not installed")

  dat_sp <- make_bmostr_missing_det_data(
    n_pat = 32L,
    n_times = 4L,
    sparse_n_obs_zero = TRUE,
    with_missing_start = TRUE
  )

  fit_sp <- suppressWarnings(mostm(
    ordered(y) ~ yprev + time + tx + (1 | id),
    data = dat_sp,
    id_var = "id",
    absorb = "4",
    start_states = c("1", "2", "3"),
    start_formula = ~ 1,
    engine = "bmostr",
    chains = 2L,
    iter_warmup = 120L,
    iter_sampling = 120L,
    parallel_chains = 2L,
    seed = 11L
  ))

  expect_s3_class(fit_sp, "bmostr_fit")
  expect_true(markov_is_path_fit(fit_sp))
  expect_equal(markov_path_fit_info(fit_sp)$n_observed_transitions, 0L)
  expect_gt(markov_path_fit_info(fit_sp)$n_stretches, 0L)

  # Fast vs R parity with (1|id) + N_obs == 0 + start_states
  old <- options(mostr.fast_path = TRUE)
  on.exit(options(old), add = TRUE)
  a_f <- avg_sops(fit_sp, times = 1:4, n_draws = 24L, seed = 7L, re_mode = "fitted")
  options(mostr.fast_path = FALSE)
  a_r <- avg_sops(fit_sp, times = 1:4, n_draws = 24L, seed = 7L, re_mode = "fitted")
  expect_lt(max(abs(a_f$estimate - a_r$estimate)), 1e-12)

  # posterior_predict() works cleanly even when N_obs == 0!
  yrep_sp <- posterior_predict(fit_sp, n_draws = 20L, re_mode = "fitted", seed = 7L)
  expect_false(anyNA(attr(yrep_sp, "y")))
  expect_gt(length(attr(yrep_sp, "y")), 0L)

  # sample_prior = "only" with start_formula = ~ s(x, k = 4)
  fit_pr <- suppressWarnings(mostm(
    ordered(y) ~ yprev + time + tx,
    data = dat_sp,
    id_var = "id",
    absorb = "4",
    start_states = c("1", "2", "3"),
    start_formula = ~ s(x, k = 4),
    engine = "bmostr",
    sample_prior = "only",
    chains = 2L,
    iter_warmup = 100L,
    iter_sampling = 100L,
    parallel_chains = 2L,
    seed = 17L
  ))
  expect_equal(fit_pr$sample_prior, "only")
  arr_pr <- as.array(fit_pr)
  expect_true("sds_start[s(x, k = 4)]" %in% dimnames(arr_pr)[[3L]])
  expect_true(all(is.finite(arr_pr)))
})
