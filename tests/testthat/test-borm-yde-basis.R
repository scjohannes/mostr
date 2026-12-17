# Cut-point basis evaluation (`ytrans`) for `borm` Y-dependent effects (`yde`).
# rmsb::borm() evaluates `ytrans(yunique)` once on all state levels and drops
# row 1 (baseline state) to form the M x m cut-point basis matrix H. Calling
# `ytrans` on one state at a time would give different scores for a basis that
# depends on the full vector of states (for example, rescaling by `max(y)` or
# `rank(y)`).

ytrans_by_highest <- function(y) as.numeric(y) / max(as.numeric(y))

yde_fake_borm <- function(ytrans, multi = FALSE) {
  if (!multi) {
    draws <- rbind(
      c(1.2, 0.1, -1.3, 0.40, 0.08, -0.60, 0.50),
      c(0.9, -0.2, -1.1, 0.10, 0.03, -0.45, -0.80)
    )
    colnames(draws) <- c("y>=2", "y>=3", "y>=4", "tx", "time", "yprev", "time * yt1")
    return(fake_borm(draws, qyde = 1L, ytrans = ytrans, cluster = FALSE))
  }
  # Multi-column ytrans (m = 2) with 2 yde predictors (q = 2: time, tx) -> 4 tau cols
  # Column-major order: (time, tx) for basis 1, then (time, tx) for basis 2.
  draws <- rbind(
    c(1.2, 0.1, -1.3, 0.40, 0.08, -0.60, 0.06, -0.04, -0.02, 0.03),
    c(0.9, -0.2, -1.1, 0.10, 0.03, -0.45, -0.05, 0.07, 0.01, -0.02)
  )
  colnames(draws) <- c(
    "y>=2", "y>=3", "y>=4", "tx", "time", "yprev",
    "time * g1", "tx * g1", "time * g2", "tx * g2"
  )
  fake_borm(draws, qyde = 2L, ytrans = ytrans, cluster = FALSE)
}

yde_basis_rows <- data.frame(
  id = c("a", "b"),
  time = c(1, 3),
  tx = c(0, 1),
  yprev = factor(c(1, 2), levels = 1:4)
)

test_that("borm ytrans basis is evaluated on all states at once, as rmsb fits it", {
  local_mocked_bindings(
    borm_design_matrix = fake_borm_design(c("tx", "time", "yprev"), yde_columns = "time")
  )
  fit <- yde_fake_borm(ytrans_by_highest)
  probs <- mostr:::predict_borm_response_markov(fit, yde_basis_rows)

  # P(Y >= k) = plogis(alpha_k + x * beta + time * tau * score_k), with the
  # scores of states 2 to 4 out of 1 to 4: 0.5, 0.75 and 1.
  scores <- ytrans_by_highest(1:4)[-1]
  for (draw in 1:2) {
    coefficient <- fit$fit$draws[draw, ]
    for (i in 1:2) {
      row <- yde_basis_rows[i, ]
      linear <- row$tx * coefficient[["tx"]] +
        row$time * coefficient[["time"]] +
        as.numeric(as.character(row$yprev)) * coefficient[["yprev"]]
      at_least <- stats::plogis(
        coefficient[1:3] + linear + row$time * coefficient[["time * yt1"]] * scores
      )
      expected <- -diff(c(1, at_least, 0))
      expect_equal(unname(probs[draw, i, ]), unname(expected), tolerance = 1e-12)
    }
  }

  # Deparsed character ytrans (rmsb 2.0-0 format) produces identical probabilities.
  fit_deparsed <- fit
  fit_deparsed$fit$ytrans <- deparse(ytrans_by_highest)
  expect_equal(
    mostr:::predict_borm_response_markov(fit_deparsed, yde_basis_rows),
    probs,
    tolerance = 1e-14
  )
})

test_that("borm multi-column ytrans contracts tau across basis columns accurately", {
  local_mocked_bindings(
    borm_design_matrix = fake_borm_design(
      c("tx", "time", "yprev"),
      yde_columns = c("time", "tx")
    )
  )
  yt_multi <- function(y) {
    yn <- as.numeric(y)
    cbind(yn - 1, (yn - 1)^2)
  }
  fit <- yde_fake_borm(yt_multi, multi = TRUE)
  probs_native <- mostr:::predict_borm_response_markov(fit, yde_basis_rows)
  probs_pure_r <- mostr:::predict_borm_response_impl(
    fit,
    yde_basis_rows,
    use_native = FALSE
  )
  expect_equal(probs_pure_r, probs_native, tolerance = 1e-14)

  H <- yt_multi(1:4)[-1, , drop = FALSE]
  for (draw in 1:2) {
    cc <- fit$fit$draws[draw, ]
    tau_mat <- matrix(cc[7:10], nrow = 2L, ncol = 2L)
    for (i in 1:2) {
      row <- yde_basis_rows[i, ]
      linear <- row$tx * cc[["tx"]] +
        row$time * cc[["time"]] +
        as.numeric(as.character(row$yprev)) * cc[["yprev"]]
      z <- c(row$time, row$tx)
      yde_shift <- as.numeric(H %*% crossprod(tau_mat, z))
      at_least <- stats::plogis(cc[1:3] + linear + yde_shift)
      expected <- -diff(c(1, at_least, 0))
      expect_equal(unname(probs_native[draw, i, ]), unname(expected), tolerance = 1e-12)
    }
  }
})

test_that("a borm ytrans that does not return finite numbers for every state is refused", {
  local_mocked_bindings(
    borm_design_matrix = fake_borm_design(c("tx", "time", "yprev"), yde_columns = "time")
  )
  one_score <- yde_fake_borm(function(y) 1)
  expect_error(
    mostr:::predict_borm_response_markov(one_score, yde_basis_rows),
    class = "mostr_error"
  )
  text_scores <- yde_fake_borm(function(y) as.character(y))
  expect_error(
    mostr:::predict_borm_response_markov(text_scores, yde_basis_rows),
    class = "mostr_error"
  )
  missing_ytrans <- yde_fake_borm(NULL)
  expect_error(
    mostr:::predict_borm_response_markov(missing_ytrans, yde_basis_rows),
    "usable `ytrans` function",
    class = "mostr_error"
  )
})
