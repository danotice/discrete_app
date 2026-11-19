valid_mixtures <- function(param, probs, bounds = TRUE, tol = 1e-8) {

  if (length(param) != length(probs)) {
    stop("`param` and `probs` must have the same length.")
  }

  if (any(!is.finite(param))) {
    stop("`param` must contain only finite values.")
  }

  if (any(!is.finite(probs))) {
    stop("`probs` must contain only finite values.")
  }

  if (any(probs < 0)) {
    stop("`probs` must be non-negative.")
  }

  if (abs(sum(probs) - 1) > tol) {
    stop("`probs` must sum to 1.")
  }

  if (bounds) {
    if (any(param < 0 | param > 1)) {
      stop("`param` must satisfy 0 <= param <= 1.")
    }
  } else {
    if (any(param <= 0 | param >= 1)) {
      stop("`param` must satisfy 0 < param < 1.")
    }
  }

  invisible(NULL)
}
use_valid_data2 = function(data0, data1, measure){

  data_error = "Invalid data input: "

  if (measure == "sensitivity") {
    if (!all(c("n11","nT1") %in% names(data0)) || !all(c("n11","nT1") %in% names(data1))) {
      data_error = paste(data_error,
                         "Number of true positives need to be given for both historic and current data to do analysis on sensitivity.")

    }
    else if (is.na(data0$n11) || is.na(data1$n11) || is.na(data0$nT1) || is.na(data1$nT1) ) {
      data_error = paste(data_error,
                         "Number of true positives need to be given for both historic and current data to do analysis on sensitivity.")
    }
    else if ((data0$n11 > data0$nT1) || (data1$n11 > data1$nT1)) {
      data_error = paste(data_error, "n11 cannot exceed nT1.")
      }
  }
  if (measure == "specificity") {
    if (!all(c("n22","nT2") %in% names(data0)) || !all(c("n22","nT2") %in% names(data1))) {
      data_error = paste(data_error,
                         "n22 and nT2 need to be given for both historic and current data to do analysis on specificity")

    }
    else if (is.na(data0$n22) || is.na(data1$n22) || is.na(data0$nT2) || is.na(data1$nT2) ) {
      data_error = paste(data_error,
                         "n22 and nT2 need to be given for both historic and current data to do analysis on specificity.")
    }
    else if ((data0$n22 > data0$nT2) || (data1$n22 > data1$nT2)) {
      data_error = paste(data_error, "n22 cannot exceed nT2.")
    }
  }

  if (data_error != "Invalid data input: ") stop(data_error)

  if (measure=="sensitivity") {
    return(list(n0=data0$n11, N0=data0$nT1, n1=data1$n11, N1=data1$nT1))
  }
  if (measure=="specificity") {
    return(list(n0=data0$n22, N0=data0$nT2, n1=data1$n22, N1=data1$nT2))
  }
}

get_measure_data <- function(data0, data1, measure) {
  cols <- switch(measure, sensitivity = c("n11", "nT1"),
                 specificity = c("n22", "nT2"))
  for (d in list(data0, data1)) {
    if (!all(cols %in% names(d)) || anyNA(d[cols]))
      stop(sprintf("`%s` and `%s` must be supplied (non-NA) for both data0 and data1.", cols[1], cols[2]), call. = FALSE)
    if (d[[cols[1]]] > d[[cols[2]]])
      stop(sprintf("`%s` cannot exceed `%s`.", cols[1], cols[2]), call. = FALSE)
  }
  list(n0 = data0[[cols[1]]], N0 = data0[[cols[2]]],
       n1 = data1[[cols[1]]], N1 = data1[[cols[2]]])
}

credible_interval_samples <- function(samples, ci_level = 0.95, ci_type = c("hpd", "central")) {

  ci_type <- match.arg(ci_type)

  if (ci_type == "hpd") {
    ci = as.numeric(
      HDInterval::hdi(samples, credMass = ci_level)
    )
  } else {
    alpha = 1-ci_level

    ci = stats::quantile(samples, probs = c(alpha / 2, 1 - alpha / 2)
    )
  }

  return(c(lower = ci[1], upper = ci[2]))
}

mixed_beta_samples = function(comps, sample_size, probs, a_post, b_post){
  #Component selection based on posterior weights
  component_indices <- sample.int(comps, size = sample_size, replace = TRUE, prob = probs)

  #Draw from the corresponding beta distribution
  samples <- stats::rbeta(sample_size, a_post[component_indices], b_post[component_indices])

  return(samples)
}
