dhm_ci = function(data0, data1, measure = c("sensitivity","specificity"),
                  gamma_grid, p_gamma,
                  param_prior = beta_hyparam(1,1), mu_prior = beta_hyparam(1,1),
                  sample_size, grid_size, ci_level = 0.95, ci_type = c("hpd","central"), keep_samples = FALSE){

  #measure = valid_measure(measure)
  measure = match.arg(measure)
  ci_type = match.arg(ci_type)

  d = get_measure_data(data0, data1, measure)
  #n0 = data_$n0; N0 = data_$N0; n1 = data_$n1; N1 = data_$N1

  valid_mixtures(gamma_grid, p_gamma, bounds=FALSE)


  post_out = dhm_posterior(d$n0, d$N0, d$n1, d$N1, gamma_grid, p_gamma,
                           param_prior$a, param_prior$b, mu_prior$a, mu_prior$b, grid_size)

  K <- length(gamma_grid)
  mixture_elements <- K * (grid_size + 1)

  # Sample from corresponding beta distribution
  samples <- mixed_beta_samples(mixture_elements, sample_size,
                                as.vector(post_out$probs_post),
                                as.vector(post_out$a_post), as.vector(post_out$b_post))

  summary = list(mean = mean(samples), median = stats::median(samples), stdev = stats::sd(samples))
  credible_interval = credible_interval_samples(samples, ci_level, ci_type)
  # return(credible_interval)

  prior_out = list(gamma = gamma_grid, p_gamma = p_gamma)
  if (measure=="sensitivity") {
    prior_out$lambda_params = param_prior
  } else {
    prior_out$theta_params = param_prior
  }
  prior_out$mu_params = mu_prior

  new_discrete_ci(credible_interval, ci_level, ci_type, summary, measure, "dhm", d, prior_out, post_out,
                  match.call(), if (keep_samples) samples)

}


dhm_posterior = function(n0, N0, n1, N1,
               gamma, p_gamma,
               a_lambda, b_lambda, a_mu, b_mu, # initial priors
               grid_size
){

  K <- length(gamma)

  # Grid points for approximating continuous expectations over mu
  g_vec <- 0:grid_size
  mu_grid <- g_vec / grid_size
  #seq(0,1,length.out=grid_size+1)
  gamma_factor <- (1 - gamma) / gamma

  # a_\lambda + \mu_g * (1-\gamma_i)/\gamma_i
  a_prior_dhm <- a_lambda + outer(mu_grid, gamma_factor)
  # b_\lambda + (1-\mu_g) * (1-\gamma_i)/\gamma_i
  b_prior_dhm <- b_lambda + outer(1 - mu_grid, gamma_factor)

  # w_{\mu_{g}}
  log_w_mu <- dbbinom(g_vec, size = grid_size, alpha = a_mu, beta = b_mu, log=TRUE)

  log_bb_lik_historical <- matrix(extraDistr::dbbinom(n0, size = N0, alpha = a_prior_dhm, beta = b_prior_dhm, log=TRUE),
                              ncol = K)
  log_bb_lik_current <- matrix(extraDistr::dbbinom(n1, size = N1, alpha = a_prior_dhm, beta = b_prior_dhm, log=TRUE),
                           ncol = K)

  # log w*_{mu_g | gamma_i; n^0_D}: normalise within each column (log-sum-exp)
  log_w_hist <- log_w_mu + log_bb_lik_historical
  col_max    <- apply(log_w_hist, 2, max)
  log_w_hist <- log_w_hist - rep(col_max + log(colSums(exp(log_w_hist - rep(col_max, each = grid_size+1)))),
                                 each = grid_size+1)

  log_joint <- log_w_hist + log_bb_lik_current + rep(log(p_gamma), each = grid_size+1)
  # Joint probability = p*(gamma_i) * w*(mu_g | gamma_i; n^0, n^1)
  joint_probabilities <- exp(log_joint - max(log_joint))
  joint_probabilities <- joint_probabilities / sum(joint_probabilities)

  p_gamma_post = colSums(joint_probabilities)

  # Posterior update
  a_post_dhm_j1 <- a_prior_dhm + n1
  b_post_dhm_j1 <- b_prior_dhm + N1 - n1

  return(list(probs_post = joint_probabilities,
              a_post = a_post_dhm_j1, b_post = b_post_dhm_j1,
              p_gamma_post = p_gamma_post))


}
