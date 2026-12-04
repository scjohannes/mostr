# cpp_mostr_scores() writes each row's slope score into row cluster_idx - 1 of
# an n_clusters-row matrix. An index above n_clusters must be refused up front:
# the slope pass would otherwise write past the end of the matrix.

test_that("cpp_mostr_scores() refuses a cluster index above n_clusters", {
  X <- matrix(c(0.5, -1, 2, 0.3), ncol = 1L)
  y_idx <- c(1L, 2L, 3L, 2L)
  alpha <- c(1, -1)
  ok <- cpp_mostr_scores(X, y_idx, alpha, 0.2, double(), c(1L, 1L, 2L, 2L), 2L)
  expect_identical(dim(ok$scores), c(2L, 3L))
  expect_error(
    cpp_mostr_scores(X, y_idx, alpha, 0.2, double(), c(1L, 1L, 2L, 5L), 2L),
    "must not exceed n_clusters"
  )
})
