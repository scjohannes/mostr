# Real rmsb::borm() fits against the readable loops, draw by draw, using only
# predict.borm(). Each Stan fit takes seconds to a minute, so these thorough
# checks run only with MOSTR_RUN_SLOW=true.

slow_borm_fit <- function(formula, ...) {
  withr::local_options(mc.cores = 2)
  suppressWarnings(mostm(
    formula,
    data = grid_data(),
    id_var = "id",
    absorb = 4L,
    engine = "borm",
    iter = 200,
    warmup = 100,
    chains = 2,
    method = "sampling",
    loo = FALSE,
    refresh = 0,
    sampling.args = list(seed = 2026),
    ...
  ))
}

# Draw-by-draw predictions from predict.borm(). For PO fits one call returns
# every draw; for yde fits rmsb 2.0-0 supports type = "fitted.ind" only with
# posterior.summary = "mean", so we evaluate one-draw copies of the fit.
slow_borm_predictor <- function(fit) {
  saved <- new.env(parent = emptyenv())
  raw_fit <- fit$fit
  has_yde <- mostr:::borm_has_yde(fit)
  function(draw) {
    function(row) {
      key <- paste(row$time, row$tx, row$age, row$yprev, row$ypprev)
      if (!has_yde) {
        if (is.null(saved[[key]])) {
          all_draws <- stats::predict(
            raw_fit,
            row,
            type = "fitted.ind",
            posterior.summary = "all",
            cint = FALSE
          )
          size <- dim(all_draws)
          saved[[key]] <- matrix(all_draws[, 1L, ], size[1L], size[3L])
        }
        return(saved[[key]][draw, ])
      }
      dkey <- paste(draw, key)
      if (is.null(saved[[dkey]])) {
        one_draw <- raw_fit
        one_draw$draws <- raw_fit$draws[draw, , drop = FALSE]
        saved[[dkey]] <- as.numeric(stats::predict(
          one_draw,
          row,
          type = "fitted.ind",
          posterior.summary = "mean",
          cint = FALSE
        ))
      }
      saved[[dkey]]
    }
  }
}

slow_borm_check <- function(fit, second_order, label) {
  times <- 1:3
  states <- 1:4
  profiles <- grid_profiles(grid_cell("orm"))
  args <- list(
    fit,
    newdata = profiles,
    times = times,
    n_draws = NULL,
    return_draws = TRUE,
    posterior_summary = "mean"
  )
  result <- do.call(sops, args)
  draws <- attr(result, "draws")
  predictor <- slow_borm_predictor(fit)

  reference <- list()
  for (key in unique(paste(draws$draw_id, draws$rowid))) {
    parts <- as.integer(strsplit(key, " ")[[1]])
    patient <- profiles[parts[2], , drop = FALSE]
    predict_transition <- predictor(parts[1])
    reference[[key]] <- if (second_order) {
      slow_second_order_sops(predict_transition, patient, times, states, 4L)
    } else {
      slow_first_order_sops(predict_transition, patient, times, states, 4L)
    }
  }

  gaps <- vapply(
    seq_len(nrow(draws)),
    function(row) {
      loop <- reference[[paste(draws$draw_id[row], draws$rowid[row])]]
      abs(
        draws$estimate[row] -
          loop[draws$time[row], as.integer(as.character(draws$state[row]))]
      )
    },
    numeric(1)
  )
  expect_lt(max(gaps), 1e-9, label = label)
}

test_that("real borm fits match the readable loop draw by draw", {
  skip_unless_slow_tier()
  skip_if_not_installed("rmsb")
  skip_if_not(
    exists("borm", envir = asNamespace("rmsb"), inherits = FALSE),
    "rmsb::borm() is not available"
  )

  slow_borm_check(
    slow_borm_fit(y ~ time + tx + age + yprev),
    second_order = FALSE,
    "first order"
  )
  slow_borm_check(
    slow_borm_fit(
      y ~ time + tx + age + yprev,
      yde = ~time,
      ytrans = function(y) as.numeric(y)
    ),
    second_order = FALSE,
    "first order, 1-col yde"
  )
  slow_borm_check(
    slow_borm_fit(
      y ~ time + tx + age + yprev,
      yde = ~time,
      ytrans = function(y) cbind(as.numeric(y), as.numeric(y)^2)
    ),
    second_order = FALSE,
    "first order, multi-col yde"
  )
  slow_borm_check(
    slow_borm_fit(y ~ time + tx + age + yprev + ypprev, p2_var = "ypprev"),
    second_order = TRUE,
    "second order"
  )
})
