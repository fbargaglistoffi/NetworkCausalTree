#' @title
#' Computation of the Effects in all NCT partitions
#'
#' @description
#' Computes the estimates in all the partitions identified by the Network Causal Tree
#'
#' @param output Desired output of the analysis. if output = "detection" only point estimates
#' are computed, if output = "estimation" both estimated effects and variances are computed
#' @param nct_partition An NCT data frame
#' @param  N Sample size
#' @param  W N x 1 vector, Individual Treatment
#' @param  G N x 1 vector, Neighborhood Treatment
#' @param  Y N x 1 vector, Observed Outcome
#' @param  X N x M matrix, Observed Covariates Matrix
#' @param  p  N x 1 vector, Probability to be assigned to the active individual intervention
#' @param  Ne N x 1 vector, Degree
#' @param  Ne_list List of N elements - where N is the sample size -
#' where each element i contains the IDs of the direct neighbors of unit i
#' @param minsize Minimum cell size used to screen discovery splits and to
#' warn about limited representation in the held-out estimation sample.
#' @param unit_ids Original network indices of the observations in W, G, and Y
#'
#' @details
#' Every estimation node, including the root, is checked against all four
#' joint exposure cells, retaining zero counts for absent levels.
#' A warning identifies the node and its counts when a cell is absent or
#' below `minsize`. Discovery-stage cell sizes do not guarantee the same
#' representation in the held-out sample. These diagnostics preserve the
#' original honest split and discovered partition.
#'
#' For a nonempty node, the Horvitz--Thompson point estimates are retained.
#' With `output = "estimation"`, a contrast's reported standard error and
#' both Wald interval bounds are `NA` if either of its two exposure groups
#' is absent. The warning identifies those groups and affected contrasts.
#' This is a reporting safeguard for the realized sample, not a statement
#' that the point estimator or the design exposure probabilities are undefined.
#' Small positive cell counts below `minsize` trigger a warning but do not
#' by themselves suppress intervals. Empty nodes have `NA` effect estimates,
#' standard errors, and intervals. The raw variance routines are unchanged.
#'
#' @return A data.frame describing the obtained Network Causal Trees.
#' Each row represents a partition of the estimated tree.
#' Columns summary:
#' - `OF`: value of the OF in the corresponding partition,
#' - `NOBS_TR`: number of training observations in the partition,
#' - `FILTER`: values of the covariates `X` that identify the partition,
#' - `NOBS_EST`: number of estimation observations in the partition,
#' - `EFF1000_EST`: estimated 1000 effects in the partitions,
#' - `EFF1101_EST`: estimated 1101 effects in the partitions,
#' - `EFF1110_EST`: estimated 1110 effects in the partitions,
#' - `EFF0100_EST`: estimated 0100 effects in the partitions.
#' Additional columns summary (only if output = "estimation"):
#' - `SE1000_EST`, `SE1101_EST`, `SE1110_EST`, `SE0100_EST`: estimated
#'   standard errors, or `NA` when the relevant exposure groups are absent.
#' - `CI1000_LOWER`, `CI1000_UPPER`, and analogous columns for the other
#'   contrasts: approximate 95% Wald interval bounds, or `NA` when unavailable.
#'
compute_effects_nct <- function(output, nct_partition, N, W, G, Y, X,
                                Ne, Ne_list, p, minsize,
                                unit_ids = seq_len(N)) {

  if (is.null(X) || ncol(X) == 0) {
    X <- NULL
  } else {
    X <- as.data.frame(X)
    # Match the positional names used to construct the discovery filters.
    colnames(X) <- paste0("X.", seq_len(ncol(X)))
  }

  data_est <- data.frame(idunit = unit_ids, W = W, G = G, Y = Y)
  if (!is.null(X)) data_est <- cbind(data_est, X)
  if (!is.null(X)) {
    colnames(data_est) <- c("idunit", "W", "G", "Y", colnames(X))
  } else {
    colnames(data_est) <- c("idunit", "W", "G", "Y")
  }

  clean_filter_text = function(text) {
    text <- gsub("data_tree", "data_est", text)
    text <- gsub("\\bNA\\s*&\\s*", "", text)
    text <- gsub("\\bNA\\b", "", text)
    text <- gsub("&\\s*&", "&", text)
    text <- gsub("^&\\s*", "", text)
    text <- gsub("\\s*&$", "", text)
    trimws(text)
  }

  # Design positivity does not guarantee representation in a realized node.
  check_exposure_counts <- function(node_data, node_row) {
    w <- node_data$W
    g <- node_data$G
    if (is.logical(w)) w <- as.integer(w)
    if (is.logical(g)) g <- as.integer(g)
    cells <- table(factor(w, levels = 0:1), factor(g, levels = 0:1))
    counts <- c("00" = cells["0", "0"], "01" = cells["0", "1"],
                "10" = cells["1", "0"], "11" = cells["1", "1"])
    represented <- c(
      "1000" = counts["10"] > 0 && counts["00"] > 0,
      "1101" = counts["11"] > 0 && counts["01"] > 0,
      "1110" = counts["11"] > 0 && counts["10"] > 0,
      "0100" = counts["01"] > 0 && counts["00"] > 0
    )

    if (any(counts == 0) || any(counts < minsize)) {
      labels <- c("(0,0)", "(0,1)", "(1,0)", "(1,1)")
      node <- if ("NODE" %in% names(nct_partition)) {
        nct_partition$NODE[node_row]
      } else {
        node_row
      }
      message <- paste0(
        "subpopulations not sufficiently represented in estimation node ", node,
        ": exposure counts (W,G): ",
        paste0(labels, "=", counts, collapse = ", "),
        "; minsize=", minsize, "."
      )
      if (any(counts == 0)) {
        message <- paste0(message, " Missing exposure groups: ",
                          paste(labels[counts == 0], collapse = ", "), ".")
        if (output == "estimation") {
          message <- paste0(
            message, " Standard errors and Wald intervals are unavailable (NA) ",
            "for contrasts: ", paste(names(represented)[!represented], collapse = ", "), "."
          )
        }
      }
      warning(message, call. = FALSE)
    }
    represented
  }

  # If output equals to "estimation", then compute the estimated conditional average
  # treatment effects and their estimated variance, in all the partitions
  # identified by the tree

  if (output=="estimation") {

    represented <- matrix(FALSE, nrow(nct_partition), 4,
                          dimnames = list(NULL, c("1000", "1101", "1110", "0100")))

    NOBS_EST <- c(rep(0,nrow(nct_partition)))

    EFFTAU1000 = EFFTAU1101 = EFFTAU1110 = EFFTAU0100 = c(rep(0, nrow(nct_partition)))

    SETAU1000 = SETAU1101 = SETAU1110 = SETAU0100 = c(rep(0,nrow(nct_partition)))

    nct_partition <- cbind(nct_partition, NOBS_EST, EFFTAU1000, SETAU1000, EFFTAU1101,
                           SETAU1101, EFFTAU1110, SETAU1110, EFFTAU0100, SETAU0100)

    # Compute the effects

    nct_partition$NOBS_EST[1]<-N
    represented[1, ] <- check_exposure_counts(data_est, 1)

    nct_partition$EFFTAU1000[1] <- EffTau1000(N = nrow(data_est), W = data_est$W, G = data_est$G,
                                              Y = data_est$Y, p = p,
                                              Ne_list = Ne_list,
                                              unit_ids = data_est$idunit)
    nct_partition$EFFTAU1101[1] <- EffTau1101(N = nrow(data_est), W = data_est$W, G = data_est$G,
                                              Y = data_est$Y, p = p,
                                              Ne_list = Ne_list,
                                              unit_ids = data_est$idunit)
    nct_partition$EFFTAU1110[1] <- EffTau1110(N = nrow(data_est), W = data_est$W, G = data_est$G,
                                              Y = data_est$Y, p = p,
                                              Ne_list = Ne_list,
                                              unit_ids = data_est$idunit)
    nct_partition$EFFTAU0100[1] <- EffTau0100(N = nrow(data_est), W = data_est$W, G = data_est$G,
                                              Y = data_est$Y, p = p,
                                              Ne_list = Ne_list,
                                              unit_ids = data_est$idunit)

    nct_partition$SETAU1000[1] <- if (!represented[1, "1000"]) NA_real_ else
      sqrt(Vartau1000(N = nrow(data_est), W = data_est$W,
                                                  G = data_est$G, Y = data_est$Y, p = p,
                                                  Ne = Ne,
                                                  Ne_list = Ne_list,
                                                  unit_ids = data_est$idunit))
    nct_partition$SETAU1101[1] <- if (!represented[1, "1101"]) NA_real_ else
      sqrt(Vartau1101(N = nrow(data_est), W = data_est$W,
                                                  G = data_est$G, Y = data_est$Y, p = p,
                                                  Ne = Ne,
                                                  Ne_list = Ne_list,
                                                  unit_ids = data_est$idunit))
    nct_partition$SETAU1110[1] <- if (!represented[1, "1110"]) NA_real_ else
      sqrt(Vartau1110(N = nrow(data_est), W = data_est$W,
                                                  G = data_est$G, Y = data_est$Y, p = p,
                                                  Ne = Ne,
                                                  Ne_list = Ne_list,
                                                  unit_ids = data_est$idunit))
    nct_partition$SETAU0100[1] <- if (!represented[1, "0100"]) NA_real_ else
      sqrt(Vartau0100(N = nrow(data_est), W = data_est$W,
                                                  G = data_est$G, Y = data_est$Y, p = p,
                                                  Ne = Ne,
                                                  Ne_list = Ne_list,
                                                  unit_ids = data_est$idunit))

    # loop over all the nodes except root
    if (nrow(nct_partition) > 1) {

      for (j in 2 : nrow(nct_partition)) {

        # Extract the filter condition
        if (!is.na(nct_partition[j, "FILTER"])) {

          texts <- clean_filter_text(nct_partition[j, "FILTER"])

          tmp <- evaluate_nct_filter(texts, data_est)

          if (sum(tmp) == 0) {
            check_exposure_counts(data_est[tmp, , drop = FALSE], j)
            nct_partition$NOBS_EST[j] <- 0
            nct_partition$EFFTAU1000[j] <- NA
            nct_partition$EFFTAU1101[j] <- NA
            nct_partition$EFFTAU1110[j] <- NA
            nct_partition$EFFTAU0100[j] <- NA
            nct_partition$SETAU1000[j] <- NA
            nct_partition$SETAU1101[j] <- NA
            nct_partition$SETAU1110[j] <- NA
            nct_partition$SETAU0100[j] <- NA
            next
          }

          this_data <- data_est[tmp, ]
          old_ids <- this_data$idunit

        } else {
          this_data <- data_est
          old_ids <- this_data$idunit
        }

        represented[j, ] <- check_exposure_counts(this_data, j)

        nct_partition$NOBS_EST[j] <- nrow(this_data)

        # computed estimated effects
        nct_partition$EFFTAU1000[j] <- EffTau1000(N = nrow(this_data), W = this_data$W, G = this_data$G,
                                                  Y = this_data$Y, p = p,
                                                  Ne_list = Ne_list,
                                                  unit_ids = old_ids)
        nct_partition$EFFTAU1101[j] <- EffTau1101(N = nrow(this_data), W = this_data$W, G = this_data$G,
                                                  Y = this_data$Y, p = p,
                                                  Ne_list = Ne_list,
                                                  unit_ids = old_ids)
        nct_partition$EFFTAU1110[j] <- EffTau1110(N = nrow(this_data), W = this_data$W, G = this_data$G,
                                                  Y = this_data$Y, p = p,
                                                  Ne_list = Ne_list,
                                                  unit_ids = old_ids)
        nct_partition$EFFTAU0100[j] <- EffTau0100(N = nrow(this_data), W = this_data$W, G = this_data$G,
                                                  Y = this_data$Y, p = p,
                                                  Ne_list = Ne_list,
                                                  unit_ids = old_ids)


        # compute standard errors
        nct_partition$SETAU1000[j] <- if (!represented[j, "1000"]) NA_real_ else
          sqrt(Vartau1000(N = nrow(this_data), W = this_data$W, G = this_data$G,
                                                      Y = this_data$Y, p = p,
                                                      Ne = Ne,
                                                      Ne_list = Ne_list,
                                                      unit_ids = old_ids))
        nct_partition$SETAU1101[j] <- if (!represented[j, "1101"]) NA_real_ else
          sqrt(Vartau1101(N = nrow(this_data), W = this_data$W, G = this_data$G,
                                                      Y = this_data$Y, p = p,
                                                      Ne = Ne,
                                                      Ne_list = Ne_list,
                                                      unit_ids = old_ids))
        nct_partition$SETAU1110[j] <- if (!represented[j, "1110"]) NA_real_ else
          sqrt(Vartau1110(N = nrow(this_data), W = this_data$W, G = this_data$G,
                                                      Y = this_data$Y, p = p,
                                                      Ne = Ne,
                                                      Ne_list = Ne_list,
                                                      unit_ids = old_ids))
        nct_partition$SETAU0100[j] <- if (!represented[j, "0100"]) NA_real_ else
          sqrt(Vartau0100(N = nrow(this_data), W = this_data$W, G = this_data$G,
                                                      Y = this_data$Y, p = p,
                                                      Ne = Ne,
                                                      Ne_list = Ne_list,
                                                      unit_ids = old_ids))
      }
    }

    names(nct_partition)[names(nct_partition) == "SETAU1000"] <- "SE1000_EST"
    names(nct_partition)[names(nct_partition) == "SETAU1101"] <- "SE1101_EST"
    names(nct_partition)[names(nct_partition) == "SETAU1110"] <- "SE1110_EST"
    names(nct_partition)[names(nct_partition) == "SETAU0100"] <- "SE0100_EST"

    # Compute 95% confidence intervals for each estimated effect
    for (effect in c("1000", "1101", "1110", "0100")) {
      estimate <- nct_partition[[paste0("EFFTAU", effect)]]
      se <- nct_partition[[paste0("SE", effect, "_EST")]]

      # Keep the point estimate, but do not report precision for absent groups.
      se[!represented[, effect]] <- NA_real_
      nct_partition[[paste0("SE", effect, "_EST")]] <- se

      nct_partition[[paste0("CI", effect, "_LOWER")]] <- estimate - 1.96 * se
      nct_partition[[paste0("CI", effect, "_UPPER")]] <- estimate + 1.96 * se
    }
  }

  # If output equals to "detection", then only compute the estimated conditional average
  # treatment effects  in all the partitions
  # identified by the tree

  if (output == "detection") {

    NOBS_EST = EFFTAU1000 = EFFTAU1101 = EFFTAU1110 = EFFTAU0100 = c(rep(0,nrow(nct_partition)))

    nct_partition <- cbind(nct_partition, NOBS_EST, EFFTAU1000, EFFTAU1101, EFFTAU1110, EFFTAU0100)

    nct_partition$NOBS_EST[1] <- N
    check_exposure_counts(data_est, 1)

    # Compute the effects

    nct_partition$EFFTAU1000[1] <- EffTau1000(N = nrow(data_est), W = data_est$W, G = data_est$G,
                                              Y = data_est$Y, p = p,
                                              Ne_list = Ne_list,
                                              unit_ids = data_est$idunit)
    nct_partition$EFFTAU1101[1] <- EffTau1101(N = nrow(data_est), W = data_est$W, G = data_est$G,
                                              Y = data_est$Y, p = p,
                                              Ne_list = Ne_list,
                                              unit_ids = data_est$idunit)
    nct_partition$EFFTAU1110[1] <- EffTau1110(N = nrow(data_est), W = data_est$W, G = data_est$G,
                                              Y = data_est$Y, p = p,
                                              Ne_list = Ne_list,
                                              unit_ids = data_est$idunit)
    nct_partition$EFFTAU0100[1] <- EffTau0100(N = nrow(data_est), W = data_est$W, G = data_est$G,
                                              Y = data_est$Y, p = p,
                                              Ne_list = Ne_list,
                                              unit_ids = data_est$idunit)

    if (nrow(nct_partition) > 1) {

      for (j in 2 : nrow(nct_partition)){


        if (!is.na(nct_partition[j, "FILTER"])) {

          texts <- clean_filter_text(nct_partition[j, "FILTER"])

          tmp <- evaluate_nct_filter(texts, data_est)

          if (sum(tmp) == 0) {
            check_exposure_counts(data_est[tmp, , drop = FALSE], j)
            nct_partition$NOBS_EST[j] <- 0
            nct_partition$EFFTAU1000[j] <- NA
            nct_partition$EFFTAU1101[j] <- NA
            nct_partition$EFFTAU1110[j] <- NA
            nct_partition$EFFTAU0100[j] <- NA
            next
          }

          this_data <- data_est[tmp, ]

          old_ids <- this_data$idunit

        } else {
          this_data <- data_est
          old_ids <- this_data$idunit
        }

        check_exposure_counts(this_data, j)

        nct_partition$NOBS_EST[j]<-nrow(this_data)
        nct_partition$EFFTAU1000[j] <- EffTau1000(N = nrow(this_data), W = this_data$W,
                                                  G = this_data$G, Y = this_data$Y,
                                                  p = p, Ne_list = Ne_list, unit_ids = old_ids)
        nct_partition$EFFTAU1101[j] <- EffTau1101(N = nrow(this_data), W = this_data$W,
                                                  G = this_data$G, Y = this_data$Y,
                                                  p = p, Ne_list = Ne_list, unit_ids = old_ids)
        nct_partition$EFFTAU1110[j] <- EffTau1110(N = nrow(this_data), W = this_data$W,
                                                  G = this_data$G, Y = this_data$Y,
                                                  p = p, Ne_list = Ne_list, unit_ids = old_ids)
        nct_partition$EFFTAU0100[j] <- EffTau0100(N = nrow(this_data), W = this_data$W,
                                                  G = this_data$G, Y = this_data$Y,
                                                  p = p, Ne_list = Ne_list, unit_ids = old_ids)

      } }
  }

  names(nct_partition)[names(nct_partition) == "NOBS"] <- "NOBS_TR"
  nct_partition$NOBS_TR <- as.numeric(nct_partition$NOBS_TR)
  nct_partition$TERMINAL <- as.character(nct_partition$TERMINAL)
  names(nct_partition)[names(nct_partition) == "EFFTAU1000"] <- "EFF1000_EST"
  names(nct_partition)[names(nct_partition) == "EFFTAU1101"] <- "EFF1101_EST"
  names(nct_partition)[names(nct_partition) == "EFFTAU1110"] <- "EFF1110_EST"
  names(nct_partition)[names(nct_partition) == "EFFTAU0100"] <- "EFF0100_EST"

  return(nct_partition)
}
