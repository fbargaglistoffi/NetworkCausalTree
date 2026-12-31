#' @title
#' Network Causal Tree

#' @description
#' Returns a Network Causal Tree, with the corresponding estimates
#'
#' @param X N x M Observed Covariates Matrix.
#' @param Y N x 1 Observed Outcome vector.
#' @param W N x 1 Individual Treatment vector.
#' @param effect_weights Treatment Effect weights vector (4 elements):
#' - alpha: weight associated to the treatment effect 1000 (effect of the
#' individual treatment, with the neighborhood treatment set at 0),
#' - beta: weight associated to the treatment effect 1101 (effect of the
#' individual treatment, with the neighborhood treatment set at 1),
#' - gamma: weight associated to the spillover effect 1110 (effect of the
#' neighborhood treatment, with the individual treatment set at 1),
#' - delta: weight associated to the spillover effect 0100 (effect of the
#' neighborhood treatment, with the individual treatment set at 0).
#' @param A N x N finite binary adjacency matrix of a simple undirected
#' network, with no isolated units and no edges between clusters.
#' @details
#' Neighborhood exposure is defined as a binary indicator:
#' G_i = 1 if unit i has at least one treated neighbor, and G_i = 0 otherwise.
#' Specifically, G_i equals 1 when the sum of A_ij W_j over all j is positive,
#' and equals 0 otherwise. Here, A is the adjacency
#' matrix and W is the individual treatment assignment vector.
#' Isolated units would have G_i = 0 under every assignment, so contrasts
#' involving G_i = 1 are not identified for a population containing them.
#' Because this function reports all four contrasts, it rejects networks
#' containing isolated units, even when the splitting criterion targets only
#' effect 1000. It does not silently remove units or redefine the population.
#' Under the supported independent Bernoulli design, 0 < p_i < 1 and at
#' least one neighbor per unit imply positive marginal probabilities for
#' all four exposure states. Zero joint probabilities for pairs can still
#' occur and are handled by the conservative variance calculations.
#'
#' Positive design probabilities do not guarantee that every exposure group
#' is observed in a realized estimation sample. All four cell counts are
#' checked at the root and every subsequent estimation node. A warning
#' identifies the node and its counts when a group is absent or a count is
#' below `minsize`. The minimum cell sizes used to accept discovery splits
#' do not guarantee the same representation in the held-out sample.
#' These diagnostics preserve the original honest split and discovered partition.
#'
#' For a nonempty node, the Horvitz--Thompson point estimate is retained even
#' if a relevant exposure group is absent. In estimation mode, the reported
#' standard error and both Wald interval bounds for that contrast are `NA`,
#' with an explicit warning identifying the missing groups and affected contrasts.
#' A missing group does not suppress intervals for contrasts that do not
#' involve it. Small positive counts below `minsize` trigger a warning but
#' do not by themselves suppress intervals. Empty nodes have `NA` estimates,
#' standard errors, and intervals. The intervals remain pointwise, approximate
#' Wald intervals; representation of all groups is not a guarantee of coverage.
#' @param K N x 1 Cluster Membership vector.
#' @param p N x 1 Probability to be assigned to the active individual
#' intervention vector.
#' @param ratio_disc Ratio of clusters to be assigned to the discovery set only.
#' @param minsize Minimum number of observations in each joint exposure cell
#' when accepting discovery splits. Also used as a diagnostic threshold for
#' the realized held-out estimation sample; see Details.
#' @param depth Depth of the tree.
#' @param method Method to compute the objective function: "singular" for NCT
#' targeted to one single effect; "composite" for NCT targeted to multiple
#' effects; "penalized" for a OF computed while considering a single effect only
#' and including a penalization term related to the variance within the leafs.
#' @param output Desired output of the analysis. if output = "detection" only
#' point estimates are computed, if output = "estimation" both estimated effects
#' and variances are computed
#'
#' @return A data.frame describing the obtained Network Causal Trees.
#' Each row represents a partition of the estimated tree.
#' Columns summary:
#' - `NOBS_TR`: number of training observations in the partition,
#' - `FILTER`: values of the covariates `X` that identify the partition,
#' - `NOBS_EST`: number of estimation observations in the partition,
#' - `EFF1000_EST`: estimated 1000 effects in the partitions,
#' - `EFF1101_EST`: estimated 1101 effects in the partitions,
#' - `EFF1110_EST`: estimated 1110 effects in the partitions,
#' - `EFF0100_EST`: estimated 0100 effects in the partitions.
#' Additional columns summary (only if output = "estimation"):
#' - `SE1000_EST`: estimated standard error of effect 1000,
#' - `SE1101_EST`: estimated standard error of effect 1101,
#' - `SE1110_EST`: estimated standard error of effect 1110,
#' - `SE0100_EST`: estimated standard error of effect 0100.
#' When `output = "estimation"`, eight additional columns report
#' approximate 95% Wald confidence intervals, calculated as
#' the estimated effect plus or minus 1.96 times its standard error:
#' - `CI1000_LOWER`, `CI1000_UPPER`: effect 1000,
#' - `CI1101_LOWER`, `CI1101_UPPER`: effect 1101,
#' - `CI1110_LOWER`, `CI1110_UPPER`: effect 1110,
#' - `CI0100_LOWER`, `CI0100_UPPER`: effect 0100.
#'
#' @importFrom dplyr rename mutate summarise filter arrange count desc lag groups
#' @importFrom igraph graph_from_data_frame V E
#' @importFrom network add.vertices add.edges delete.vertices delete.edges
#' @importFrom network get.vertex.attribute get.edge.attribute set.edge.attribute
#' @importFrom network list.edge.attributes list.vertex.attributes "%v%<-"
#' @importFrom stats decompose spectrum rnorm runif na.omit rbinom
#' @importFrom stringi stri_detect_fixed
#' @importFrom data.tree Node
#'
#' @export



NetworkCausalTree <- function(X, Y, W,
                              effect_weights = c(1,0,0,0),
                              A = NULL,
                              K = NULL,
                              p = NULL,
                              ratio_disc,
                              depth = 3,
                              minsize = 10,
                              method = "singular",
                              output = "estimation"){

  N <- length(W)

  if (is.null(K) || length(K) != N || anyNA(K)) {
    stop("K must be a non-NULL cluster membership vector of length N without missing values.")
  }

  k <- length(unique(K))

  if (is.null(p)) {
    warning(
      "No treatment assignment probabilities 'p' supplied. ",
      "Using the default p = rep(0.2, N), which is only appropriate ",
      "for a homogeneous Bernoulli design with assignment probability 0.2. ",
      "Estimates may be incorrect under other treatment assignment designs.",
      call. = FALSE
    )
    p <- rep(0.2, N)
  }

  if (!is.numeric(p) || length(p) != N ||
      anyNA(p) || any(!is.finite(p)) ||
      any(p <= 0 | p >= 1)) {
    stop("p must be a numeric vector of length N with all values strictly between 0 and 1.")
  }

  if (!is.character(method) || length(method) != 1 ||
      is.na(method) ||
      !method %in% c("singular", "composite", "penalized")) {
    stop("method must be one of: singular, composite, penalized.")
  }

  if (!is.character(output) || length(output) != 1 ||
      is.na(output) ||
      !output %in% c("detection", "estimation")) {
    stop("output must be either detection or estimation.")
  }

  if (!is.numeric(effect_weights) ||
      length(effect_weights) != 4 ||
      anyNA(effect_weights) ||
      any(!is.finite(effect_weights)) ||
      any(effect_weights < 0)) {
    stop("effect_weights must contain four finite, non-negative numeric values.")
  }

  alpha <- effect_weights[1]
  beta <- effect_weights[2]
  gamma <- effect_weights[3]
  delta <- effect_weights[4]

  if (alpha + beta + gamma + delta != 1) {
    stop('Effect weights must add up to one.')
  }

  # If method = singular or penalized, there should be one effect
  if ((length(which(effect_weights > 0)) > 1) & (method == "singular" | method == "penalized")) {
    stop('If method is set to singular or penalized there should be only one effect.')
  }

  # If method = composite, there should be at least two effects
  if (1 %in% effect_weights & method == "composite") {
    stop('If method is set to composite there should be at least two effects.')
  }

  # Check if there is an adjacency matrix
  if (is.null(A)) {
    stop('You have to specify the Adjacency Matrix A.')
  }

  # The network exposure and pairwise-dependence routines assume a
  # simple, undirected adjacency matrix on the N study units.
  if (!identical(dim(A), c(N, N))) {
    stop("A must be an N x N adjacency matrix.")
  }

  if (anyNA(A)) {
    stop("A cannot contain missing values.")
  }

  if (!(is.numeric(A) || is.logical(A) || inherits(A, "Matrix")) ||
      any(!is.finite(A)) || any(A != 0 & A != 1)) {
    stop("A must contain only finite binary entries (0 or 1).")
  }

  if (!isTRUE(all(A == t(A)))) {
    stop("A must be symmetric (undirected network).")
  }

  if (any(diag(A) != 0)) {
    stop("A must have a zero diagonal (no self-loops).")
  }

  if (any(A[row(A) != col(A) & outer(K, K, "!=")] != 0)) {
    stop("A must be block diagonal with respect to K (no between-cluster edges).")
  }

  if (ratio_disc <= 0 || ratio_disc >= 1) {
    stop("ratio_disc must be strictly between 0 and 1.")
  }

  if (k < 2) {
    stop("At least two clusters are required for honest sample splitting.")
  }

  nclusters_disc <- round(k * ratio_disc)

  if (nclusters_disc < 1) {
    stop("ratio_disc is too low; no clusters are assigned to the discovery sample. Please use a higher ratio_disc.")
  }

  if (nclusters_disc >= k) {
    stop("ratio_disc is too high; no clusters remain for the estimation sample. Please use a lower ratio_disc.")
  }

  # Compute network - specific information (the degree Ne, the number of treated friends Ne_treated,
  # The value of the neighborhood exposure G and the list of direct neighbors Ne_list)

  Ne <- rowSums(A)
  # All four contrasts are reported, independently of the splitting weights.
  # Reject the unsupported population instead of changing its membership.
  if (any(Ne == 0)) {
    stop("A contains isolated units: exposure G = 1 has zero probability for these units. ",
         "NetworkCausalTree reports all four contrasts and requires no isolated units; ",
         "no units have been removed.")
  }
  Ne_treated <- as.vector(A %*% W)
  G = rep(1,N)
  G[Ne_treated == 0] <- 0
  Ne_list <- vector(mode = "list", length = N)

  for (i in  1:N) {
    Ne_list[[i]] <- which(A[i,] > 0)
  }

  # Sample the clusters to be assigned to the discovery set
  clusters_disc <- sample(unique(K), size = nclusters_disc, replace = FALSE)
  disc_units <- which(K %in% clusters_disc)
  N_tr <- length(disc_units)
  N_est <- N - N_tr

  Ne_list_disc <- lapply(disc_units, function(id) {
    neigh <- intersect(Ne_list[[id]], disc_units)
    match(neigh, disc_units)
  })

  # Compute the population effects
  population_effects <- compute_population_effects(
    N = length(disc_units),
    W = W[disc_units],
    G = G[disc_units],
    Y = Y[disc_units],
    p = p,
    Ne_list = Ne_list,
    unit_ids = disc_units
  )

  # Generate the tree on the discovery set
  tree <- sprout_nct(method = method,
                     sampled_clusters = clusters_disc,
                     depth = depth,
                     minsize = minsize,
                     alpha = alpha,
                     beta = beta,
                     gamma = gamma,
                     delta = delta,
                     N = N,
                     W = W,
                     G = G,
                     Y = Y,
                     X = X,
                     K = K,
                     Ne = Ne,
                     p = p,
                     population_effects = population_effects,
                     Ne_list = Ne_list,
                     N_tr = N_tr,
                     N_est = N_est)


  # Replace NA in FILTER with "NA"
  tree$FILTER <- as.character(tree$FILTER)
  tree$FILTER[is.na(tree$FILTER)] <- "NA"

  clusters_est <- setdiff(unique(K), clusters_disc)
  est_units <- which(K %in% clusters_est)

  A_est <- A[est_units, est_units, drop = FALSE]
  Ne_est <- rowSums(A_est)
  G_est <- G[est_units]
  Ne_list_est <- Ne_list

  # Compute estimates on the full tree
  tree_with_estimates <- compute_effects_nct(output = output,
                                             nct_partition = tree,
                                             N = length(est_units),
                                             W = W[est_units],
                                             G = G_est,
                                             Y = Y[est_units],
                                             X = X[est_units, , drop = FALSE],
                                             p = p,
                                             Ne = Ne,
                                             Ne_list = Ne_list,
                                             unit_ids = est_units,
                                             minsize = minsize)

  return(tree_with_estimates)

}
