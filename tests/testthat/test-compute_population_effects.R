test_that("compute_population_effects returns correct vector with stubbed marginal probabilities", {
  N <- 8
  W <- c(0, 0, 1, 0, 0, 1, 1, 1)
  Ne_list <- list(2, 1, 4, 3, 6, 5, 8, 7)
  G <- vapply(Ne_list, function(ids) as.integer(any(W[ids] == 1)), integer(1))
  Y <- c(5, 5, 10, 7, 7, 10, 20, 20)
  p <- rep(0.5, N)

  expect_equal(G, c(0, 0, 0, 1, 1, 0, 1, 1))
  # Stub pi only to isolate HT arithmetic; the observed network remains valid.
  # Two observations per cell and weight 2 retain the expected contrasts.
  
  mock_pi <- function(...) rep(0.5, length(list(...)[[1]]))
  
  with_mocked_bindings(
    pi = mock_pi,
    {
      expected <- c(2.5, 6.5, 5, 1)
      
      result <- compute_population_effects(N, W, G, Y, p, Ne_list)
      
      expect_length(result, 4)
      expect_type(result, "double")
      expect_equal(result, expected, tolerance = 1e-8)
    }
  )
})
