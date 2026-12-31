test_that("split is rejected when one child fails minsize", {
  
  W <- rep(c(0, 0, 1, 1), 3)
  Y <- seq_len(12)
  
  X <- data.frame(X.1 = c(rep(0, 8), rep(1, 4)))
  
  p <- rep(0.5, 12)
  # The 00 and 11 units form triangles; each 01 unit is paired with a 10 unit.
  Ne_list <- list(c(5, 9), 3, 2, c(8, 12), c(1, 9), 7,
                  6, c(4, 12), c(1, 5), 11, 10, c(4, 8))
  Ne <- lengths(Ne_list)
  G <- vapply(Ne_list, function(ids) as.integer(any(W[ids] == 1)), integer(1))

  expect_equal(G, rep(c(0, 1, 0, 1), 3))
  expect_equal(as.numeric(table(W[1:8], G[1:8])), rep(2, 4))
  expect_equal(as.numeric(table(W[9:12], G[9:12])), rep(1, 4))
  
  result <- identify_partitions_nct(
    method = "singular",
    alpha = 1, beta = 0, gamma = 0, delta = 0,
    depth = 2,
    minsize = 2,
    N = 12,
    W = W, G = G, Y = Y, X = X,
    p = p, Ne = Ne, Ne_list = Ne_list,
    population_effects = rep(1, 4)
  )
  
  expect_equal(nrow(result), 1)
  expect_equal(result$TERMINAL[1], "LEAF")
})

test_that("split is rejected when missing covariates prevent a valid partition", {
  
  W <- rep(c(0, 0, 1, 1), 5)
  Y <- seq_len(20)
  
  X <- data.frame(X.1 = c(rep(0, 8), rep(1, 11), NA_real_))
  
  p <- rep(0.5, 20)
  # Five-unit cycles connect the 00 units and the 11 units separately.
  Ne_list <- list(c(5, 17), 3, 2, c(8, 20), c(1, 9), 7,
                  6, c(4, 12), c(5, 13), 11, 10, c(8, 16),
                  c(9, 17), 15, 14, c(12, 20), c(13, 1),
                  19, 18, c(16, 4))
  Ne <- lengths(Ne_list)
  G <- vapply(Ne_list, function(ids) as.integer(any(W[ids] == 1)), integer(1))

  expect_equal(G, rep(c(0, 1, 0, 1), 5))
  
  result <- identify_partitions_nct(
    method = "singular",
    alpha = 1, beta = 0, gamma = 0, delta = 0,
    depth = 2,
    minsize = 1,
    N = 20,
    W = W, G = G, Y = Y, X = X,
    p = p, Ne = Ne, Ne_list = Ne_list,
    population_effects = rep(1, 4)
  )
  
  expect_equal(nrow(result), 1)
  expect_equal(result$TERMINAL[1], "LEAF")
})

