# Conditional, pointwise state intervals with fitted process parameters held
# fixed. These intervals retain all within-year state covariance terms; they
# omit uncertainty in fitted process variances/covariances. Sourcing this file
# defines functions only and neither fits models nor writes output.

.ci_quadrature <- local({
  cache <- new.env(parent = emptyenv())
  function(n) {
    key <- as.character(n)
    if (!exists(key, cache, inherits = FALSE)) {
      J <- matrix(0, n, n)
      J[cbind(seq_len(n - 1L), 2:n)] <- sqrt(seq_len(n - 1L))
      eig <- eigen(J + t(J), symmetric = TRUE)
      assign(key, list(grid = as.matrix(expand.grid(eig$values, eig$values)),
        weight = as.vector(outer(eig$vectors[1, ]^2, eig$vectors[1, ]^2))), cache)
    }
    get(key, cache, inherits = FALSE)
  }
})

# Write X = mu + A z, z ~ N(0,I), and rotate the first factor toward the
# gradient of total biomass. Integrating this dominant factor analytically
# leaves a smooth two-dimensional Gaussian integral. Negative loadings are
# allowed: a sum of exponentials is convex, and its sublevel set is an interval.
# Root searches cover [-12,12]; the omitted normal probability is < 4e-33.
.ci_sum_distribution <- function(mu, V, n, direction = "gradient") {
  eig <- eigen((V + t(V)) / 2, symmetric = TRUE)
  if (min(eig$values) <= 0) stop("State covariance must be positive definite")
  A <- eig$vectors %*% diag(sqrt(eig$values), 3L)
  scale <- sum(exp(mu))
  if (direction == "gradient") {
    first <- drop(crossprod(A, exp(mu)))
    first <- first / sqrt(sum(first^2))
    rotation <- qr.Q(qr(cbind(first, diag(3L))))
    if (sum(rotation[, 1] * first) < 0) rotation[, 1] <- -rotation[, 1]
    A <- A %*% rotation
  } else if (sum(exp(mu) * A[, 1]) < 0) A[, 1] <- -A[, 1]
  rule <- .ci_quadrature(n)
  coefficient <- exp(sweep(rule$grid %*% t(A[, 2:3, drop = FALSE]),
    2L, mu - log(scale), "+"))
  a <- A[, 1L]
  N <- nrow(coefficient)
  value <- function(z, index = seq_len(N), derivative = FALSE) {
    terms <- cbind(coefficient[index, 1] * exp(a[1] * z),
      coefficient[index, 2] * exp(a[2] * z),
      coefficient[index, 3] * exp(a[3] * z))
    if (derivative) drop(terms %*% a) else rowSums(terms)
  }
  # Locate a possible interior minimum once, independently of the CDF argument.
  left <- rep(-12, N); right <- rep(12, N)
  dl <- value(left, derivative = TRUE)
  dr <- value(right, derivative = TRUE)
  minimum <- ifelse(dl >= 0, -12, 12)
  interior <- which(dl < 0 & dr > 0)
  if (length(interior)) {
    lo <- rep(-12, length(interior)); hi <- rep(12, length(interior))
    for (iteration in seq_len(44L)) {
      mid <- (lo + hi) / 2
      below <- value(mid, interior, TRUE) < 0
      lo[below] <- mid[below]; hi[!below] <- mid[!below]
    }
    minimum[interior] <- (lo + hi) / 2
  }
  minimum_value <- value(minimum)
  left_value <- value(left); right_value <- value(right)

  root <- function(s, index, lo, hi, increasing) {
    z <- pmin(hi, pmax(lo, rep(0, length(index))))
    active <- seq_along(index)
    # Safeguarded Newton iteration is faster than per-node uniroot/bisection.
    # If Newton approaches a minimum, its bracket still guarantees convergence.
    for (iteration in seq_len(55L)) {
      if (!length(active)) break
      k <- active
      f <- value(z[k], index[k]) - s
      df <- value(z[k], index[k], TRUE)
      below <- if (increasing) f < 0 else f > 0
      lo[k[below]] <- z[k[below]]
      hi[k[!below]] <- z[k[!below]]
      done <- abs(f) < 2e-13 * max(s, 1) | hi[k] - lo[k] < 2e-11
      candidate <- z[k] - f / df
      unsafe <- !is.finite(candidate) | candidate <= lo[k] | candidate >= hi[k]
      candidate[unsafe] <- (lo[k[unsafe]] + hi[k[unsafe]]) / 2
      z[k[!done]] <- candidate[!done]
      active <- k[!done]
    }
    if (length(active)) stop("Conditional sum root failed to converge")
    z
  }
  cdf <- function(s) {
    if (s <= 0) return(0)
    s <- s / scale
    lower <- left; upper <- right
    possible <- minimum_value < s
    lower_index <- which(possible & left_value > s)
    upper_index <- which(possible & right_value > s)
    if (length(lower_index)) lower[lower_index] <- root(s, lower_index,
      left[lower_index], minimum[lower_index], FALSE)
    if (length(upper_index)) upper[upper_index] <- root(s, upper_index,
      minimum[upper_index], right[upper_index], TRUE)
    probability <- pnorm(upper) - pnorm(lower)
    probability[!possible] <- 0
    max(0, min(1, sum(rule$weight * probability)))
  }
  quantile <- function(p) {
    high <- sum(exp(mu + 8 * sqrt(diag(V))))
    while (cdf(high) < p) high <- 2 * high
    uniroot(function(s) cdf(s) - p, c(0, high),
      tol = max(1e-11, scale * 1e-11))$root
  }
  list(cdf = cdf, quantile = quantile)
}

# A separate numerical method for the occasional nearly cancelling regional
# process: adaptively integrate two regional log-biomasses, with the third
# region's conditional Gaussian CDF evaluated analytically. The cubature error
# estimate is retained. Normal tails beyond +/-9 contribute less than 5e-19.
.ci_adaptive_distribution <- function(mu, V, tolerance = 2e-7) {
  if (!requireNamespace("cubature", quietly = TRUE))
    stop("Adaptive fallback requires the installed cubature package")
  analytic <- which.max(exp(mu) / sqrt(diag(solve(V))))
  pair <- setdiff(1:3, analytic)
  pair_chol <- chol(V[pair, pair])
  beta <- solve(V[pair, pair], V[pair, analytic])
  sd <- sqrt(V[analytic, analytic] - sum(V[analytic, pair] * beta))
  max_error <- 0
  evaluations <- 0L
  cdf <- function(s) {
    if (s <= 0) return(0)
    integrand <- function(x) {
      centered <- t(x) %*% pair_chol
      remainder <- s - rowSums(exp(sweep(centered, 2, mu[pair], "+")))
      probability <- numeric(length(remainder))
      positive <- remainder > 0
      conditional_mean <- mu[analytic] + drop(centered %*% beta)
      probability[positive] <- pnorm((log(remainder[positive]) -
        conditional_mean[positive]) / sd)
      matrix(probability * dnorm(x[1, ]) * dnorm(x[2, ]), nrow = 1)
    }
    # Split the normal mass into central and tail rectangles. A single broad
    # rectangle can miss a narrow nonzero strip and underestimate its error.
    cuts <- c(-9, -4, -2, -1, 0, 1, 2, 4, 9)
    integral <- error <- 0
    for (i in seq_len(length(cuts) - 1L)) for (j in seq_len(length(cuts) - 1L)) {
      mass <- diff(pnorm(cuts[c(i, i + 1L)])) * diff(pnorm(cuts[c(j, j + 1L)]))
      result <- cubature::hcubature(integrand, c(cuts[i], cuts[j]),
        c(cuts[i + 1L], cuts[j + 1L]), tol = tolerance,
        absError = tolerance * mass, maxEval = 100000L,
        vectorInterface = TRUE)
      error <- error + result$error
      integral <- integral + result$integral
      evaluations <<- evaluations + result$functionEvaluations
      if (result$returnCode != 0L || !is.finite(result$integral))
        stop("Adaptive conditional integration failed")
    }
    max_error <<- max(max_error, error)
    max(0, min(1, integral))
  }
  quantile <- function(p) {
    high <- sum(exp(mu + 8 * sqrt(diag(V))))
    while (cdf(high) < p) high <- 2 * high
    uniroot(function(s) cdf(s) - p, c(0, high),
      tol = max(1e-10, sum(exp(mu)) * 1e-10))$root
  }
  list(cdf = cdf, quantile = quantile,
    diagnostics = function() list(error = max_error, evaluations = evaluations))
}

# Numerical error is the maximum CDF change at both interval endpoints and
# at truth when the two-dimensional quadrature order is increased. Validity
# requires this change <= tolerance and endpoint quantile residuals < 1e-7.
# A nonconverged result retains its estimates and explicit valid=FALSE flag.
score_intervals <- function(mean, covariance, truth, level = .90,
                            tolerance = 2e-6,
                            orders = c(12L, 20L, 32L, 48L, 72L, 108L, 160L)) {
  mean <- as.matrix(mean)
  stopifnot(ncol(mean) == 3L, length(covariance) == nrow(mean),
    length(truth) == nrow(mean), level > 0, level < 1,
    length(orders) >= 2L, all(diff(orders) > 0))
  probability <- c((1 - level) / 2, (1 + level) / 2)
  rows <- lapply(seq_len(nrow(mean)), function(t) {
    tryCatch({
      mu <- mean[t, ]; V <- covariance[[t]]
      lognormal_mean <- exp(mu + diag(V) / 2)
      exact_variance <- sum(outer(lognormal_mean, lognormal_mean) * expm1(V))
      linear_variance <- drop(crossprod(exp(mu), V %*% exp(mu)))
      direction <- if (linear_variance < .25 * exact_variance) "eigen" else "gradient"
      distribution <- .ci_sum_distribution(mu, V, orders[1L], direction)
      endpoint <- vapply(probability, distribution$quantile, numeric(1L))
      cdf_truth <- distribution$cdf(truth[t])
      error <- Inf
      for (n in orders[-1L]) {
        fine <- .ci_sum_distribution(mu, V, n, direction)
        check <- vapply(c(endpoint, truth[t]), fine$cdf, numeric(1L))
        error <- max(abs(check - c(probability, cdf_truth)))
        fine_endpoint <- vapply(probability, fine$quantile, numeric(1L))
        endpoint_error <- max(abs(fine_endpoint - endpoint)) /
          max(sum(exp(mean[t, ])), .Machine$double.eps)
        endpoint <- fine_endpoint
        cdf_truth <- check[3L]
        distribution <- fine
        if (error <= tolerance && endpoint_error <= tolerance) break
      }
      residual <- max(abs(vapply(endpoint, distribution$cdf, numeric(1)) - probability))
      valid <- is.finite(error) && error <= tolerance &&
        endpoint_error <= tolerance && residual < 1e-7
      numerical_method <- paste(direction, "factor Gaussian quadrature")
      if (!valid) {
        adaptive <- .ci_adaptive_distribution(mu, V, tolerance / 20)
        endpoint <- vapply(probability, adaptive$quantile, numeric(1))
        cdf_truth <- adaptive$cdf(truth[t])
        residual <- max(abs(vapply(endpoint, adaptive$cdf, numeric(1)) - probability))
        adaptive_fine <- .ci_adaptive_distribution(mu, V, tolerance / 100)
        check <- vapply(c(endpoint, truth[t]), adaptive_fine$cdf, numeric(1))
        error <- max(adaptive$diagnostics()$error,
          adaptive_fine$diagnostics()$error, abs(check - c(probability, cdf_truth)))
        residual <- max(residual, abs(check[1:2] - probability))
        cdf_truth <- check[3L]
        # This method has an adaptive CDF error estimate rather than a
        # successive-order endpoint difference; the latter is inapplicable.
        endpoint_error <- NA_real_
        valid <- error <= tolerance && residual < 1e-7
        numerical_method <- "adaptive regional conditional integration"
        n <- NA_integer_
      }
      data.frame(lower = endpoint[1], upper = endpoint[2],
        covered = truth[t] >= endpoint[1] && truth[t] <= endpoint[2],
        width = diff(endpoint), cdftruth = cdf_truth,
        integration_error = error, relative_endpoint_error = endpoint_error,
        quantile_residual = residual, quadrature_order = n,
        numerical_method = numerical_method,
        valid = valid, failure = if (valid) "" else "Quadrature tolerance exceeded",
        pointwise = TRUE, process_parameter_uncertainty_included = FALSE)
    }, error = function(e) data.frame(lower = NA_real_, upper = NA_real_,
      covered = NA, width = NA_real_, cdftruth = NA_real_,
      integration_error = NA_real_, relative_endpoint_error = NA_real_,
      quantile_residual = NA_real_, quadrature_order = NA_integer_, valid = FALSE,
      numerical_method = "failed",
      failure = conditionMessage(e), pointwise = TRUE,
      process_parameter_uncertainty_included = FALSE))
  })
  do.call(rbind, rows)
}

score_scalar_intervals <- function(mean, variance, truth, level = .90) {
  stopifnot(length(mean) == length(variance), length(mean) == length(truth),
    all(is.finite(mean)), all(is.finite(variance)), all(variance >= 0),
    level > 0, level < 1)
  z <- qnorm((1 + level) / 2)
  lower <- exp(mean - z * sqrt(variance))
  upper <- exp(mean + z * sqrt(variance))
  data.frame(lower = lower, upper = upper, covered = truth >= lower & truth <= upper,
    width = upper - lower, cdftruth = plnorm(truth, mean, sqrt(variance)),
    integration_error = 0, relative_endpoint_error = 0, quantile_residual = 0,
    quadrature_order = 0L, numerical_method = "analytic scalar lognormal",
    valid = TRUE, failure = "", pointwise = TRUE,
    process_parameter_uncertainty_included = FALSE)
}
