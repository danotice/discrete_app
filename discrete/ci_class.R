new_discrete_ci = function(interval, ci_level, ci_type, summary, measure, model,
                       data, prior, posterior, call, samples = NULL) {
  structure(
    list(interval = interval, ci_level = ci_level, ci_type = ci_type, summary = summary,
         measure = measure, model = model, data = data, prior = prior,
         posterior = posterior, samples = samples, call = call),
    class = c(model, "discrete_ci")
  )
}

print.discrete_ci <- function(x, digits = 3, ...) {
  cat(sprintf("%g%% %s interval for %s [%s]\n",
              100 * x$ci_level, x$ci_type, x$measure, x$model))
  print(round(x$interval, digits))
  invisible(x)
}

plot.discrete_ci <- function(x, ...) {
  plot_data = data.frame(model = x$model, mean = x$summary$mean,
                         lower = x$interval["lower"], upper = x$interval["upper"])

  ggplot(plot_data, aes(y=model, x=mean, xmin=lower, xmax=upper)) +
    geom_pointrange() +
    theme_minimal()

}
