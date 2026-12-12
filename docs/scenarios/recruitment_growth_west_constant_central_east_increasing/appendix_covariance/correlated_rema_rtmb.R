# Covariance-aware REMA extension for complete, annual regional survey series.
# The Gaussian log states are integrated exactly by a Kalman filter. RTMB
# differentiates this marginal likelihood; no C++ compilation is needed.
# Required: RTMB. This is an exploratory extension, not part of rema 1.2.0.

# A nonnegative Cholesky diagonal permits positive-semidefinite Q, including
# zero process variances. Off-diagonal entries of L are unrestricted.
process_covariance <- function(parameters) {
  L <- diag(parameters$q_diag)
  L[lower.tri(L)] <- parameters$q_lower
  tcrossprod(L)
}

parameters_from_Q <- function(Q) {
  L <- t(chol(Q)) # Used only to construct strictly positive-definite starts.
  list(q_diag = diag(L), q_lower = L[lower.tri(L)])
}

# Used both on the RTMB automatic-differentiation tape and with numeric inputs.
regional_filter <- function(log_index, obs_variance, Q,
                            initial_mean = 10, initial_variance = 1e6) {
  n_year <- nrow(log_index)
  n_area <- ncol(log_index)
  I <- diag(n_area)
  predicted_mean <- filtered_mean <- vector("list", n_year)
  predicted_cov <- filtered_cov <- vector("list", n_year)
  nll <- 0
  for (tt in seq_len(n_year)) {
    a <- if (tt == 1L) rep(initial_mean, n_area) else filtered_mean[[tt - 1L]]
    P <- if (tt == 1L) initial_variance * I else filtered_cov[[tt - 1L]] + Q
    R <- diag(obs_variance[tt, ], nrow = n_area)
    F <- P + R
    innovation <- log_index[tt, ] - a
    nll <- nll - RTMB::dmvnorm(log_index[tt, ], mu = a, Sigma = F, log = TRUE)
    K <- P %*% solve(F)
    m <- a + drop(K %*% innovation)
    # Joseph form avoids subtracting two nearly equal diffuse covariances.
    C <- (I - K) %*% P %*% t(I - K) + K %*% R %*% t(K)
    C <- (C + t(C)) / 2
    predicted_mean[[tt]] <- a
    predicted_cov[[tt]] <- P
    filtered_mean[[tt]] <- m
    filtered_cov[[tt]] <- C
  }
  list(nll = nll, predicted_mean = predicted_mean, predicted_cov = predicted_cov,
       filtered_mean = filtered_mean, filtered_cov = filtered_cov)
}

make_correlated_rema <- function(index, cv, start_Q, extra_cv = 1e-7) {
  stopifnot(is.matrix(index), is.matrix(cv), identical(dim(index), dim(cv)),
            nrow(index) > 1L, ncol(index) > 1L,
            all(is.finite(index)), all(index > 0),
            all(is.finite(cv)), all(cv > 0),
            identical(dim(start_Q), c(ncol(index), ncol(index))))
  # Retain the native observation centering and fixed extra-CV convention.
  log_index <- log(index)
  obs_variance <- log1p((cv + extra_cv)^2)
  objective <- function(parameters) {
    Q <- process_covariance(parameters)
    regional_filter(log_index, obs_variance, Q)$nll
  }
  RTMB::MakeADFun(objective, parameters_from_Q(start_Q), silent = TRUE)
}

# Exact conditional log-state distribution at the fitted Q. The returned
# covariance is V_t = Var(x_t | all observations, Q), not process covariance Q.
regional_smoother <- function(filter) {
  n_year <- length(filter$filtered_mean)
  smoothed_mean <- filter$filtered_mean
  smoothed_cov <- filter$filtered_cov
  for (tt in rev(seq_len(n_year - 1L))) {
    J <- filter$filtered_cov[[tt]] %*% solve(filter$predicted_cov[[tt + 1L]])
    smoothed_mean[[tt]] <- filter$filtered_mean[[tt]] + drop(J %*%
      (smoothed_mean[[tt + 1L]] - filter$predicted_mean[[tt + 1L]]))
    V <- filter$filtered_cov[[tt]] + J %*%
      (smoothed_cov[[tt + 1L]] - filter$predicted_cov[[tt + 1L]]) %*% t(J)
    smoothed_cov[[tt]] <- (V + t(V)) / 2
  }
  list(mean = do.call(rbind, smoothed_mean), covariance = smoothed_cov)
}

# Exact first two moments of the correlated lognormal regional biomasses.
# The native-style point estimate is the sum of marginal medians exp(m_i).
# The posterior mean of the total additionally includes V_ii / 2.
regional_total_moments <- function(mean, covariance) {
  posterior_area_mean <- exp(mean + diag(covariance) / 2)
  biomass_covariance <- outer(posterior_area_mean, posterior_area_mean) *
    expm1(covariance)
  total_variance <- sum(biomass_covariance)
  diagonal_only_variance <- sum(diag(biomass_covariance))
  list(point = sum(exp(mean)), posterior_mean = sum(posterior_area_mean),
       posterior_sd = sqrt(total_variance), variance = total_variance,
       diagonal_only_sd = sqrt(diagonal_only_variance),
       off_diagonal_variance = total_variance - diagonal_only_variance,
       biomass_covariance = biomass_covariance)
}
