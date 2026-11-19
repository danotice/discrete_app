dcp_ci = function(data0, data1, measure = c("sensitivity","specificity"),
                  tau_grid, p_tau,
                  param_prior = beta_hyparam(1,1),
                  sample_size, grid_size, ci_level = 0.95, ci_type = c("hpd","central"), keep_samples = FALSE){

  #measure = valid_measure(measure)
  measure = match.arg(measure)
  ci_type = match.arg(ci_type)

  d = get_measure_data(data0, data1, measure)
  #n0 = data_$n0; N0 = data_$N0; n1 = data_$n1; N1 = data_$N1

  # tau in (0,1)
  valid_mixtures(tau_grid, p_tau, bounds=FALSE)

  post_out = dcp_posterior(d$n0, d$N0, d$n1, d$N1, tau_grid, p_tau, param_prior$a, param_prior$b, grid_size)

  K <- length(tau_grid)
  mixture_elements <- K * (grid_size + 1)

  # Sample from corresponding beta distribution
  samples <- mixed_beta_samples(mixture_elements, sample_size,
                                as.vector(post_out$probs_post),
                                as.vector(post_out$a_post), as.vector(post_out$b_post))

  summary = list(mean = mean(samples), median = stats::median(samples), stdev = stats::sd(samples))
  credible_interval = credible_interval_samples(samples, ci_level, ci_type)
  # return(credible_interval)

  prior_out = list(tau = tau_grid, p_tau = p_tau)
  if (measure=="sensitivity") {
    prior_out$lambda_params = param_prior
  } else {
    prior_out$theta_params = param_prior
  }

  new_discrete_ci(credible_interval, ci_level, ci_type, summary, measure, "dcp", d, prior_out, post_out,
                  match.call(), if (keep_samples) samples)


}

dcp_posterior = function(n0, N0, n1, N1,
               tau, p_tau,
               a, b, # initial priors
               grid_size
) {

  K <- length(tau)

  #Grid points for approximating continuous expectations over lambda_0
  g_vec <- 0:grid_size
  lambda0_grid <- g_vec / grid_size
  #seq(0,1,length.out=grid_size+1)

  tau_factor = (1 - tau) / tau
  a_prior_dcp = a + outer(lambda0_grid, tau_factor)
  b_prior_dcp = b + outer(1 - lambda0_grid, tau_factor)

  #BetaBinomial
  #w*_{lambda0,g | tau_i}
  log_w_lambda0 <- extraDistr::dbbinom(g_vec, size = grid_size, alpha = a + n0, beta = b + N0 - n0, log=TRUE)
  log_bb_lik_grid = matrix(extraDistr::dbbinom(n1, size = N1, alpha = a_prior_dcp, beta = b_prior_dcp, log=TRUE),
                          ncol = K)

  # Joint probability = p*(tau_i) * w*(lambda0_g | tau_i), normalised over the whole grid
  log_joint <- log_w_lambda0 + log_bb_lik_grid + rep(log(p_tau), each = grid_size + 1)
  joint_probabilities <- exp(log_joint - max(log_joint))
  joint_probabilities <- joint_probabilities / sum(joint_probabilities)

  p_tau_post = colSums(joint_probabilities)

  #posterior update
  a_post_dcp <- a_prior_dcp + n1
  b_post_dcp <- b_prior_dcp + N1 - n1


  return(list(probs_post = joint_probabilities, a_post = a_post_dcp, b_post = b_post_dcp,
              p_tau_post = p_tau_post))

}
