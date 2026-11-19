dpp_ci = function(data0, data1, measure = c("sensitivity","specificity"),
                  alpha0_grid, p_alpha0,
                  param_prior = beta_hyparam(1,1),
                  sample_size, ci_level = 0.95, ci_type = c("hpd","central"), keep_samples = FALSE){

  #measure = valid_measure(measure)
  measure = match.arg(measure)
  ci_type = match.arg(ci_type)

  d = get_measure_data(data0, data1, measure)
  #n0 = data_$n0; N0 = data_$N0; n1 = data_$n1; N1 = data_$N1

  valid_mixtures(alpha0_grid, p_alpha0, bounds=TRUE)

  post_out = dpp_posterior(d$n0, d$N0, d$n1, d$N1, alpha0_grid, p_alpha0, param_prior$a, param_prior$b)

  K = length(alpha0_grid)
  #Draw from the corresponding beta distribution
  samples = mixed_beta_samples(K, sample_size, post_out$probs_post, post_out$a_post, post_out$b_post)

  summary = list(mean = mean(samples), median = stats::median(samples), stdev = stats::sd(samples))
  credible_interval = credible_interval_samples(samples, ci_level, ci_type)
  # return(credible_interval)

  prior_out = list(alpha0 = alpha0_grid, p_alpha0 = p_alpha0)
  if (measure=="sensitivity") {
    prior_out$lambda_params = param_prior
  } else {
    prior_out$theta_params = param_prior
  }

  new_discrete_ci(credible_interval, ci_level, ci_type, summary, measure, "dpp", d, prior_out, post_out,
                 match.call(), if (keep_samples) samples)

}

dpp_posterior = function(n0, N0, n1, N1,
               alpha0, p_alpha0,
               a, b # initial priors
               ) {

  #prior update
  a_prior_dpp <- alpha0 *n0 + a
  b_prior_dpp <- alpha0 *(N0 - n0) + b

  #BetaBinomial(n | N, alpha = a_lambda + alpha0_grid * n0, beta = b_lambda + alpha0_grid * (N0 - n0))
  log_marginal_likelihood <- extraDistr::dbbinom(n1, size = N1, alpha = a_prior_dpp, beta = b_prior_dpp, log = TRUE)

  #posterior update
  a_post_dpp <- a_prior_dpp + n1
  b_post_dpp <- b_prior_dpp + N1 - n1

  #p*_{alpha_{0,i}}
  total_log_num_dpp <- log_marginal_likelihood + log(p_alpha0)
  max_log_dpp       <- max(total_log_num_dpp)
  p_alpha0_post     <- exp(total_log_num_dpp - max_log_dpp) / sum(exp(total_log_num_dpp - max_log_dpp))

  return(list(probs_post = p_alpha0_post, a_post = a_post_dpp, b_post = b_post_dpp))
}
