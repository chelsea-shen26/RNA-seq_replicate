# Historical qvalue calculation used for the 0.1% FDR analyses in this project.
historical_qvalue <- function(p) {
  lambda <- seq(0, 0.90, 0.05)
  pi0_by_lambda <- vapply(
    lambda,
    function(value) mean(p >= value) / (1 - value),
    numeric(1)
  )
  pi0 <- predict(smooth.spline(lambda, pi0_by_lambda, df = 3), x = max(lambda))$y
  pi0 <- min(pi0, 1)

  # Tie handling matches the historical qvalue source code.
  sorted_index <- sort.list(p)
  p_factor <- factor(p)
  cumulative_ties <- cumsum(tabulate(as.integer(p_factor)))
  ranks <- rep(cumulative_ties, tabulate(as.integer(p_factor)))
  ranks[sorted_index] <- ranks

  q_value <- pi0 * length(p) * p / ranks
  descending <- order(p, decreasing = TRUE)
  q_value[descending] <- cummin(q_value[descending])
  pmin(q_value, 1)
}
