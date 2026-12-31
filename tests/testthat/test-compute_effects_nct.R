test_that("compute_effects_nct runs on tiny tree and returns valid output", {
  N <- 16
  W <- rep(c(0, 0, 1, 1), 4)
  # Some dyads cross the leaf boundary, so derive G on the full network.
  Ne_list <- as.list(c(5, 3, 2, 8, 1, 7, 6, 4,
                       13, 11, 10, 16, 9, 15, 14, 12))
  G <- vapply(Ne_list, function(ids) as.integer(any(W[ids] == 1)), integer(1))
  Y <- 1 + W + G
  p <- rep(0.5, N)
  Ne <- lengths(Ne_list)

  expect_equal(G, rep(c(0, 1, 0, 1), 4))

  X <- matrix(c(rep(0, 12), rep(1, 4)), ncol = 1)
  colnames(X) <- "X.1"

  nct_partition <- data.frame(
    NODE = c(1, 2, 3),
    OF = c(0, 0.2, 0.2),
    NOBS = c(N, 12, 4),
    FILTER = c(NA, "data_tree$X.1 < 1", "data_tree$X.1 >= 1"),
    TERMINAL = c("SPLIT", "LEAF", "LEAF")
  )

  output <- "estimation"
  # All four exposure cells are present; only the smaller leaf is below minsize.
  minsize <- 2
  expect_equal(as.numeric(table(W[1:12], G[1:12])), rep(3, 4))
  expect_equal(as.numeric(table(W[13:16], G[13:16])), rep(1, 4))

  expect_warning(
    result <- compute_effects_nct(
      output = output,
      nct_partition = nct_partition,
      N = N,
      W = W, G = G, Y = Y, X = X,
      Ne = Ne, Ne_list = Ne_list,
      p = p, minsize = minsize
    ),
    "subpopulations not sufficiently represented"
  )

  expect_s3_class(result, "data.frame")

  expect_equal(nrow(result), 3)
  expect_equal(result$NOBS_EST, c(16, 12, 4))

  required_columns <- c("NODE","FILTER","TERMINAL","NOBS_TR","NOBS_EST",
                        "EFF1000_EST","SE1000_EST","CI1000_LOWER","CI1000_UPPER",
                        "EFF1101_EST","SE1101_EST","CI1101_LOWER","CI1101_UPPER",
                        "EFF1110_EST","SE1110_EST","CI1110_LOWER","CI1110_UPPER",
                        "EFF0100_EST","SE0100_EST","CI0100_LOWER","CI0100_UPPER")

  expect_true(all(required_columns %in% colnames(result)))

  expect_true(all(sapply(result$EFF1000_EST, is.numeric)))
  expect_true(all(sapply(result$SE1000_EST, is.numeric)))

  for (effect in c("1000", "1101", "1110", "0100")) {
    est <- result[[paste0("EFF", effect, "_EST")]]
    se <- result[[paste0("SE", effect, "_EST")]]

    lower <- result[[paste0("CI", effect, "_LOWER")]]
    upper <- result[[paste0("CI", effect, "_UPPER")]]

    # With pi = 1/4 and balanced cells in each node, every HT contrast is 1.
    expect_equal(est, rep(1, 3))
    expect_true(all(is.finite(se)))
    expect_equal(lower, est - 1.96 * se)
    expect_equal(upper, est + 1.96 * se)
  }
})

