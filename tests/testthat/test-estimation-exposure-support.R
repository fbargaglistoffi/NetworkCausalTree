# Four dyads with every realized exposure cell represented twice.
# Exposures are computed on the full network before selecting focal units.
nct_support_args <- function(unit_ids = seq_len(8), output = "estimation",
                             minsize = 1) {
  W <- c(0, 0, 1, 0, 0, 1, 1, 1)
  Ne_list <- as.list(c(2L, 1L, 4L, 3L, 6L, 5L, 8L, 7L))
  G <- vapply(Ne_list, function(neighbors) as.numeric(any(W[neighbors] == 1)),
              numeric(1))
  Y <- 1 + W + G
  list(
    output = output,
    nct_partition = data.frame(NODE = 1, OF = 0, NOBS = length(unit_ids),
                               FILTER = NA_character_, TERMINAL = "LEAF"),
    N = length(unit_ids), W = W[unit_ids], G = G[unit_ids], Y = Y[unit_ids],
    X = matrix(unit_ids, ncol = 1), Ne = rep(1, 8), Ne_list = Ne_list,
    p = rep(0.5, 8), minsize = minsize, unit_ids = unit_ids
  )
}

# Capture only the new representation diagnostic; unrelated warnings still fail.
nct_support_capture <- function(expr) {
  messages <- character()
  value <- withCallingHandlers(expr, warning = function(w) {
    if (startsWith(conditionMessage(w), "subpopulations not sufficiently represented")) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  })
  list(value = value, messages = messages)
}

nct_support_expect_intervals <- function(result, row, available) {
  effects <- c("1000", "1101", "1110", "0100")
  for (i in seq_along(effects)) {
    effect <- effects[i]
    columns <- c(paste0("SE", effect, "_EST"),
                 paste0("CI", effect, "_LOWER"), paste0("CI", effect, "_UPPER"))
    values <- unlist(result[row, columns], use.names = FALSE)
    if (available[i]) {
      expect_true(all(is.finite(values)), info = effect)
      estimate <- result[[paste0("EFF", effect, "_EST")]][row]
      expect_equal(values[2:3], estimate + c(-1, 1) * 1.96 * values[1])
    } else {
      expect_true(all(is.na(values)), info = effect)
    }
  }
}

test_that("the reviewer's public-interface example diagnoses an unsupported root", {
  A <- matrix(0, 4, 4)
  A[1, 2] <- A[2, 1] <- A[3, 4] <- A[4, 3] <- 1
  args <- list(X = matrix(0, 4, 1), Y = rep(1, 4), W = rep(0, 4),
               A = A, K = c("a", "a", "b", "b"), p = rep(0.5, 4),
               effect_weights = c(1, 0, 0, 0), ratio_disc = 0.5,
               depth = 1, minsize = 1, method = "singular", output = "estimation")
  original <- args
  set.seed(1)
  observed <- nct_support_capture(do.call(NetworkCausalTree, args))
  fit <- observed$value
  expect_length(observed$messages, 1)
  expect_match(observed$messages, "estimation node 1:.*\\(0,0\\)=2")
  expect_match(observed$messages, "Missing exposure groups: \\(0,1\\), \\(1,0\\), \\(1,1\\)")
  expect_match(observed$messages, "unavailable \\(NA\\).*1000, 1101, 1110, 0100")
  expect_equal(fit$NOBS_TR, 2)
  expect_equal(fit$NOBS_EST, 2)
  effects <- paste0("EFF", c("1000", "1101", "1110", "0100"), "_EST")
  # Each dyad unit has design probability 1/4 for state (0,0).
  expect_equal(unlist(fit[1, effects], use.names = FALSE), c(-4, 0, 0, -4))
  nct_support_expect_intervals(fit, 1, rep(FALSE, 4))
  expect_identical(args, original)

  args$output <- "detection"
  set.seed(1)
  detection <- nct_support_capture(do.call(NetworkCausalTree, args))
  expect_equal(detection$value, fit[, names(detection$value)])
  expect_length(detection$messages, 1)
  expect_false(grepl("Standard errors|Wald intervals", detection$messages))
  expect_false(any(grepl("^SE|^CI", names(detection$value))))
})

test_that("wholly absent treatment or exposure levels are checked at all nodes", {
  cases <- list(
    W0 = list(ids = c(1L, 2L, 4L, 5L), available = c(FALSE, FALSE, FALSE, TRUE)),
    W1 = list(ids = c(3L, 6L, 7L, 8L), available = c(FALSE, FALSE, TRUE, FALSE)),
    G0 = list(ids = c(1L, 2L, 3L, 6L), available = c(TRUE, FALSE, FALSE, FALSE)),
    G1 = list(ids = c(4L, 5L, 7L, 8L), available = c(FALSE, TRUE, FALSE, FALSE))
  )
  for (case in cases) {
    args <- nct_support_args(case$ids)
    root <- nct_support_capture(do.call(compute_effects_nct, args))
    expect_length(root$messages, 1)
    expect_match(root$messages, "estimation node 1")
    nct_support_expect_intervals(root$value, 1, case$available)
    # Independent HT arithmetic: all marginal exposure probabilities are 1/4.
    means <- vapply(c("00", "01", "10", "11"), function(cell) {
      4 * sum(args$Y[paste0(args$W, args$G) == cell]) / args$N
    }, numeric(1))
    expected <- unname(c(means["10"] - means["00"], means["11"] - means["01"],
                         means["11"] - means["10"], means["01"] - means["00"]))
    effects <- paste0("EFF", c("1000", "1101", "1110", "0100"), "_EST")
    expect_equal(unlist(root$value[1, effects], use.names = FALSE), expected)

    args <- nct_support_args()
    args$X <- matrix(as.integer(seq_len(8) %in% case$ids), ncol = 1)
    args$nct_partition <- data.frame(
      NODE = c(1, 7, 13), OF = 0, NOBS = c(8, 4, 4),
      FILTER = c(NA, "X.1 == 1", "X.1 == 0"),
      TERMINAL = c("PARENT", "LEAF", "LEAF")
    )
    original <- args
    descendants <- nct_support_capture(do.call(compute_effects_nct, args))
    expect_length(descendants$messages, 2)
    expect_match(descendants$messages[1], "estimation node 7")
    expect_match(descendants$messages[2], "estimation node 13")
    nct_support_expect_intervals(descendants$value, 1, rep(TRUE, 4))
    nct_support_expect_intervals(descendants$value, 2, case$available)
    expect_equal(unlist(descendants$value[2, effects], use.names = FALSE), expected)
    expect_equal(descendants$value$NOBS_EST, c(8, 4, 4))
    columns <- c("NODE", "OF", "FILTER", "TERMINAL")
    expect_identical(descendants$value[, columns], args$nct_partition[, columns])
    expect_identical(args, original)
  }
})

test_that("a missing cell masks only contrasts involving that cell", {
  args <- nct_support_args()
  available <- list("00" = c(FALSE, TRUE, TRUE, FALSE),
                    "01" = c(TRUE, FALSE, TRUE, FALSE),
                    "10" = c(FALSE, TRUE, FALSE, TRUE),
                    "11" = c(TRUE, FALSE, FALSE, TRUE))
  for (cell in names(available)) {
    ids <- which(paste0(args$W, args$G) != cell)
    observed <- nct_support_capture(do.call(compute_effects_nct, nct_support_args(ids)))
    expect_length(observed$messages, 1)
    nct_support_expect_intervals(observed$value, 1, available[[cell]])
  }
})

test_that("small positive counts warn without suppressing represented contrasts", {
  args <- nct_support_args(minsize = 2)
  expect_no_warning(reference <- do.call(compute_effects_nct, args))
  effects <- paste0("EFF", c("1000", "1101", "1110", "0100"), "_EST")
  ses <- paste0("SE", c("1000", "1101", "1110", "0100"), "_EST")
  expect_equal(unlist(reference[1, effects], use.names = FALSE), rep(1, 4))
  # Direct dyad arithmetic gives variance contrasts (4, 12, 12, 4).
  expect_equal(unlist(reference[1, ses], use.names = FALSE), sqrt(c(4, 12, 12, 4)))
  nct_support_expect_intervals(reference, 1, rep(TRUE, 4))
  args$minsize <- 3
  observed <- nct_support_capture(do.call(compute_effects_nct, args))
  expect_length(observed$messages, 1)
  expect_match(observed$messages, "minsize=3")
  expect_false(grepl("Missing exposure groups|unavailable", observed$messages))
  expect_identical(observed$value, reference)
})

test_that("empty nodes are diagnosed and retain unavailable estimates", {
  for (output in c("estimation", "detection")) {
    args <- nct_support_args(output = output)
    args$nct_partition <- data.frame(
      NODE = c(1, 7, 13), OF = 0, NOBS = c(8, 4, 4),
      FILTER = c(NA, "X.1 > 100", "X.1 <= 100"),
      TERMINAL = c("PARENT", "LEAF", "LEAF")
    )
    observed <- nct_support_capture(do.call(compute_effects_nct, args))
    expect_length(observed$messages, 1)
    expect_match(observed$messages, "estimation node 7.*\\(0,0\\)=0.*\\(1,1\\)=0")
    expect_equal(observed$value$NOBS_EST, c(8, 0, 8))
    columns <- grep("^EFF|^SE|^CI", names(observed$value), value = TRUE)
    expect_true(all(is.na(observed$value[2, columns])))
    expect_true(all(vapply(observed$value[columns], is.double, logical(1))))
  }
})

test_that("logical inputs retain their numeric exposure-cell representation", {
  args <- nct_support_args()
  expect_no_warning(reference <- do.call(compute_effects_nct, args))
  args$W <- as.logical(args$W)
  args$G <- as.logical(args$G)
  expect_no_warning(observed <- do.call(compute_effects_nct, args))
  expect_identical(observed, reference)
})

test_that("absent groups are diagnosed even when minsize is zero", {
  args <- nct_support_args(c(1L, 2L, 3L, 6L), minsize = 0)
  observed <- nct_support_capture(do.call(compute_effects_nct, args))
  expect_length(observed$messages, 1)
  expect_match(observed$messages, "Missing exposure groups")
  nct_support_expect_intervals(observed$value, 1, c(TRUE, FALSE, FALSE, FALSE))
})
