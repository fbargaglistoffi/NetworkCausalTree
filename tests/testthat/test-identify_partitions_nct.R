test_that("identify_partitions_nct runs without error and returns a tree dataframe", {
  set.seed(100)
  
  N <- 8
  W <- c(0, 0, 1, 0, 0, 1, 1, 1)
  Ne_list <- list(2, 1, 4, 3, 6, 5, 8, 7)
  G <- vapply(Ne_list, function(ids) as.integer(any(W[ids] == 1)), integer(1))
  Y <- 1 + W + G + rnorm(N, 0, 0.1)
  p <- rep(0.5, N)
  Ne <- lengths(Ne_list)
  expect_equal(as.numeric(table(W, G)), rep(2, 4))
  
  X <- matrix(seq_len(N), ncol = 1)
  colnames(X) <- "X.1"
  
  population_effects <- rep(1,4)
  # for composite, they should add to 1, but for singular, normalization doesn't
  # matter
  alpha <- beta <- gamma <- delta <- 1
  depth <- 1
  minsize <- 1
  
  result <- identify_partitions_nct(
    method = "singular",
    alpha = alpha, beta = beta, gamma = gamma, delta = delta,
    depth = depth, minsize = minsize,
    N = N, W = W, G = G, Y = Y, X = X,
    p = p, Ne = Ne, Ne_list = Ne_list,
    population_effects = population_effects
  )
  
  expect_s3_class(result, "data.frame")
  
  # >= 1 row
  expect_gte(nrow(result), 1)
  
  expect_true(all(c("NODE","OF","NOBS","FILTER","TERMINAL") %in% colnames(result)))
  
  expect_true(all(result$TERMINAL %in% c("SPLIT", "LEAF")))
  
  expect_true(all(is.numeric(result$OF) | is.na(result$OF)))
})
