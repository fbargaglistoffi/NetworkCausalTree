test_that("Vartau1101 computes variance on a realizable network", {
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

  res <- Vartau1101(N, Y, W, G, p, Ne, Ne_list)

  # Vary11 = 432, Vary01 = 128, and Covy(11,01) = -104.
  expect_equal(res, (432 + 128 - 2 * (-104)) / N^2)
})
