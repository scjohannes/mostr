# The borm prediction and recursion code, checked draw by draw against the readable
# loops in helper-slow-loop.R. Sampling from Stan is too slow for the default run,
# so these fits are made by hand: the draws are real numbers, the transition
# probabilities depend on time, treatment and both previous states, and only the
# design matrix is mocked. test-borm.R and test-slow-borm.R cover the design
# matrix with real fits.

# `absorb`: the absorbing states the hand-made fit records, as
# `mostm(absorb = )` records them on a real fit.
# `yde_mode`: "none" (PO), "single" (1-col ytrans), or "multi" (2-col ytrans).
markov_fake_borm <- function(
  yde_mode = c("none", "single", "multi"),
  second_order = FALSE,
  absorb = 4L
) {
  yde_mode <- match.arg(yde_mode)
  p2_var <- if (second_order) "ypprev"
  draws <- rbind(
    c(1.2, 0.1, -1.3, 0.40, 0.08, -0.60, -0.25),
    c(0.9, -0.2, -1.1, 0.10, 0.03, -0.45, -0.35),
    c(1.5, 0.3, -1.6, 0.70, 0.12, -0.75, -0.15),
    c(1.1, 0.0, -1.2, 0.25, 0.05, -0.55, -0.30)
  )
  colnames(draws) <- c("y>=2", "y>=3", "y>=4", "tx", "time", "yprev", "ypprev")
  if (yde_mode == "none") {
    return(fake_borm(draws, p2_var = p2_var, absorb = absorb))
  }
  if (yde_mode == "single") {
    return(fake_borm(
      cbind(draws, "time * yt1" = c(0.05, -0.10, 0.15, 0.02)),
      qyde = 1L,
      ytrans = function(y) as.numeric(y) - 1,
      p2_var = p2_var,
      absorb = absorb
    ))
  }
  # Multi-column ytrans (m = 2) with 1 yde predictor (`time`) -> 2 tau columns.
  fake_borm(
    cbind(
      draws,
      "time * g1" = c(0.04, -0.06, 0.08, 0.02),
      "time * g2" = c(-0.01, 0.02, -0.02, 0.01)
    ),
    qyde = 1L,
    ytrans = function(y) {
      yn <- as.numeric(y) - 1
      cbind(yn, yn^2)
    },
    p2_var = p2_var,
    absorb = absorb
  )
}

markov_fake_design <- fake_borm_design(
  c("tx", "time", "yprev", "ypprev"),
  yde_columns = "time"
)

# One draw's transition probabilities for one row, written from the model:
# P(Y >= k) = plogis(alpha_k + x * beta + z * (H_k %*% tau)).
markov_fake_transition <- function(model, draw) {
  raw <- model$fit
  coefficient <- raw$draws[draw, ]
  qyde <- raw$qyde %||% 0L
  H <- if (qyde > 0L) {
    mat <- raw$ytrans(raw$yunique)
    if (!is.matrix(mat)) mat <- matrix(mat, ncol = 1L)
    mat[-1L, , drop = FALSE]
  }
  function(row) {
    x <- markov_fake_design(model, row)
    linear <- sum(x[1, ] * coefficient[colnames(x)])
    tau <- if (qyde > 0L) {
      tau_vec <- coefficient[seq.int(length(coefficient) - ncol(H) + 1L, length(coefficient))]
      as.numeric(row$time * (H %*% tau_vec))
    } else {
      0
    }
    at_least <- c(1, stats::plogis(coefficient[1:3] + linear + tau), 0)
    -diff(at_least)
  }
}

markov_fake_profiles <- function() {
  data.frame(
    id = c("a", "b", "c", "d"),
    time = 1,
    tx = c(0, 1, 0, 1),
    marker = c(1L, 1L, 1L, 0L),
    yprev = factor(c(1, 2, 3, 2), levels = 1:4),
    ypprev = factor(c(3, 1, 2, 2), levels = 1:4)
  )
}

markov_fake_reference <- function(model, profiles, times, absorb, second_order) {
  n_draws <- nrow(model$fit$draws)
  lapply(seq_len(n_draws), function(draw) {
    predict_transition <- markov_fake_transition(model, draw)
    lapply(seq_len(nrow(profiles)), function(i) {
      patient <- profiles[i, , drop = FALSE]
      if (second_order) {
        slow_second_order_sops(predict_transition, patient, times, 1:4, absorb)
      } else {
        slow_first_order_sops(predict_transition, patient, times, 1:4, absorb)
      }
    })
  })
}

markov_fake_cases <- list(
  list(label = "first order PO", yde_mode = "none", second_order = FALSE),
  list(label = "first order 1-col yde", yde_mode = "single", second_order = FALSE),
  list(label = "first order multi-col yde", yde_mode = "multi", second_order = FALSE),
  list(label = "second order PO", yde_mode = "none", second_order = TRUE),
  list(label = "second order 1-col yde", yde_mode = "single", second_order = TRUE),
  list(label = "second order multi-col yde", yde_mode = "multi", second_order = TRUE)
)

test_that("borm sops() draws match the readable loop draw by draw", {
  local_mocked_bindings(borm_design_matrix = markov_fake_design)
  profiles <- markov_fake_profiles()
  times <- 1:4

  for (case in markov_fake_cases) {
    for (absorb in list(4L, c(3L, 4L))) {
      model <- markov_fake_borm(case$yde_mode, case$second_order, absorb)
      # SOP calls refuse a start in an absorbing state, and for second-order
      # models also an absorbing state two visits back.
      keep <- !as.character(profiles$yprev) %in% as.character(absorb)
      if (case$second_order) {
        keep <- keep & !as.character(profiles$ypprev) %in% as.character(absorb)
      }
      kept <- profiles[keep, , drop = FALSE]
      rownames(kept) <- NULL
      args <- list(
        model,
        newdata = kept,
        times = times,
        n_draws = NULL,
        return_draws = TRUE,
        posterior_summary = "mean"
      )
      result <- do.call(sops, args)
      draws <- attr(result, "draws")
      reference <- markov_fake_reference(
        model,
        kept,
        times,
        absorb,
        case$second_order
      )

      expect_identical(
        nrow(draws),
        nrow(model$fit$draws) * nrow(kept) * length(times) * 4L
      )
      gaps <- vapply(
        seq_len(nrow(draws)),
        function(row) {
          loop <- reference[[draws$draw_id[row]]][[draws$rowid[row]]]
          abs(
            draws$estimate[row] -
              loop[draws$time[row], as.integer(as.character(draws$state[row]))]
          )
        },
        numeric(1)
      )
      expect_lt(
        max(gaps),
        1e-9,
        label = paste(case$label, "absorbing", toString(absorb))
      )

      # The reported estimate is the mean over draws.
      means <- vapply(
        seq_len(nrow(result)),
        function(row) {
          mean(vapply(
            reference,
            function(one_draw) {
              one_draw[[result$rowid[row]]][
                result$time[row],
                as.integer(as.character(result$state[row]))
              ]
            },
            numeric(1)
          ))
        },
        numeric(1)
      )
      expect_equal(result$estimate, means, tolerance = 1e-10)
    }
  }
})

test_that("borm avg_sops() draws match averaging the loop within unequal groups", {
  local_mocked_bindings(borm_design_matrix = markov_fake_design)
  profiles <- markov_fake_profiles()
  times <- 1:3

  for (case in markov_fake_cases) {
    model <- markov_fake_borm(case$yde_mode, case$second_order)
    args <- list(
      model,
      newdata = profiles,
      by = "marker",
      times = times,
      n_draws = NULL,
      return_draws = TRUE,
      posterior_summary = "mean"
    )
    result <- do.call(avg_sops, args)
    draws <- attr(result, "draws")
    reference <- markov_fake_reference(
      model,
      profiles,
      times,
      4L,
      case$second_order
    )

    gaps <- vapply(
      seq_len(nrow(draws)),
      function(row) {
        members <- which(profiles$marker == draws$marker[row])
        values <- vapply(
          reference[[draws$draw_id[row]]][members],
          function(loop) {
            loop[draws$time[row], as.integer(as.character(draws$state[row]))]
          },
          numeric(1)
        )
        abs(draws$estimate[row] - mean(values))
      },
      numeric(1)
    )
    expect_lt(max(gaps), 1e-9, label = case$label)
  }
})
