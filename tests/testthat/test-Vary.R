test_that("Vary computes variance on a realizable network", {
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

  v00 <- Vary(w = 0, g = 0, Y, W, G, p, Ne, Ne_list)

  # The two observed 00 units share a dyad: diagonal 24 plus
  # two ordered covariance terms of 12, with pi = pij = 1/4.
  expect_equal(v00, 48)
})
