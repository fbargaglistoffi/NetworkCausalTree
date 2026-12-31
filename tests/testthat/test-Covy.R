test_that("Covy computes the covariance correction on a realizable network", {
  N <- 8
  W <- c(0, 0, 1, 0, 0, 1, 1, 1)
  Ne_list <- list(2, 1, 4, 3, 6, 5, 8, 7)
  G <- vapply(Ne_list, function(ids) as.integer(any(W[ids] == 1)), integer(1))
  Y <- 1 + W + G
  p <- rep(0.5, N)
  Ne <- lengths(Ne_list)

  # Four dyads give two units in every observed joint exposure cell.
  expect_equal(G, c(0, 0, 0, 1, 1, 0, 1, 1))
  expect_equal(as.numeric(table(W, G)), rep(2, 4))

  c0010 <- Covy(N = N, 0, 0, 1, 0, W, G, Y, p, Ne, Ne_list)

  # For pi = 1/4, the diagonal and incompatible-neighbor corrections
  # each equal 2 * (1^2 + 1^2 + 2^2 + 2^2) = 20.
  expect_equal(c0010, -40)
})
