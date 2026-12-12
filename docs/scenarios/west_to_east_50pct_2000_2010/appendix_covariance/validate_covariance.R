# Independent numerical validation. Run from the movement scenario directory:
# Rscript appendix_covariance/validate_covariance.R
# Does not simulate, refit, or modify the saved data and fitted results.
library(RTMB)
source("appendix_covariance/correlated_rema_rtmb.R")
fit <- readRDS("appendix_covariance/output/correlated_rema_fit.rds")
z <- log(fit$index)
r <- log1p((fit$cv + 1e-7)^2)
stopifnot(max(r) == min(r))
checks <- data.frame(check = character(), value = numeric(), tolerance = numeric(),
                     passed = logical())
record <- function(name, value, tolerance) {
  checks[nrow(checks) + 1L, ] <<- list(name, value, tolerance,
                                      is.finite(value) && value <= tolerance)
}

# Batch Gaussian integration independent of the Kalman filter/smoother.
# Rotating regions into the eigenvectors of Q leaves the common observation
# variance and isotropic proper initial prior diagonal. For each rotated series,
# Cov(z) = r I + q H + initial_variance 11', H_st = min(s-1, t-1).
# Woodbury integrates the large proper initial variance without forming its
# ill-conditioned dense covariance. Conditional states satisfy m=z-r C^-1 d
# and V=r I-r^2 C^-1. This includes exactly zero process eigenvalues.
batch_gaussian <- function(z, r, Q, initial_mean = 10, initial_variance = 1e6) {
  n <- nrow(z)
  p <- ncol(z)
  ee <- eigen(Q, symmetric = TRUE)
  stopifnot(min(ee$values) > -1e-12)
  q <- pmax(ee$values, 0)
  U <- ee$vectors
  zr <- z %*% U
  mr <- drop(rep(initial_mean, p) %*% U)
  H <- outer(seq_len(n) - 1, seq_len(n) - 1, pmin)
  posterior_mean <- matrix(NA_real_, n, p)
  posterior_variance <- matrix(NA_real_, n, p)
  W <- matrix(NA_real_, n, p)
  score_trace <- numeric(p)
  nll <- 0
  for (j in seq_len(p)) {
    M <- r * diag(n) + q[j] * H
    ch <- chol(M)
    Mi <- chol2inv(ch)
    u <- rowSums(Mi)
    denom <- 1 / initial_variance + sum(u)
    Ci <- Mi - tcrossprod(u) / denom
    d <- zr[, j] - mr[j]
    w <- drop(Ci %*% d)
    W[, j] <- w
    nll <- nll + (n * log(2 * pi) + 2 * sum(log(diag(ch))) +
                  log1p(initial_variance * sum(u)) + sum(d * w)) / 2
    posterior_mean[, j] <- zr[, j] - r * w
    posterior_variance[, j] <- r - r^2 * diag(Ci)
    score_trace[j] <- sum(Ci * t(H)) / 2
  }
  V <- lapply(seq_len(n), function(t) {
    U %*% diag(posterior_variance[t, ], p) %*% t(U)
  })
  # Gradient G in d nll = trace(G dQ). At a PSD boundary minimum G must be
  # PSD and G Q zero, up to optimization tolerance. Cross-terms matter here.
  rotated_score <- diag(score_trace, p) - crossprod(W, H %*% W) / 2
  list(nll = nll, mean = posterior_mean %*% t(U), covariance = V,
       score = U %*% rotated_score %*% t(U), process_eigen = ee)
}

batch <- batch_gaussian(z, r[1], fit$Q)
record("independent batch marginal nll error", abs(batch$nll - fit$optimizer$objective), 1e-7)
record("independent batch smoothed mean maximum error", max(abs(batch$mean - fit$smoothed$mean)), 1e-8)
record("independent batch within-year covariance maximum error",
       max(vapply(seq_len(nrow(z)), function(t) {
         max(abs(batch$covariance[[t]] - fit$smoothed$covariance[[t]]))
       }, numeric(1))), 1e-10)

# Five-point finite differences at a strictly interior Cholesky parameter.
interior <- list(q_diag = c(0.08, 0.10, 0.07), q_lower = c(-0.01, 0.02, -0.005))
obj <- make_correlated_rema(fit$index, fit$cv, process_covariance(interior))
theta <- unlist(interior, use.names = FALSE)
independent_fn <- function(par) {
  pars <- list(q_diag = par[1:3], q_lower = par[4:6])
  batch_gaussian(z, r[1], process_covariance(pars))$nll
}
h <- 1e-4
fd <- vapply(seq_along(theta), function(j) {
  delta <- rep(0, length(theta)); delta[j] <- h
  (-independent_fn(theta + 2 * delta) + 8 * independent_fn(theta + delta) -
     8 * independent_fn(theta - delta) + independent_fn(theta - 2 * delta)) / (12 * h)
}, numeric(1))
ad_gradient <- drop(obj$gr(theta))
record("interior RTMB versus independent batch nll error", abs(obj$fn(theta) - independent_fn(theta)), 1e-7)
record("interior RTMB gradient relative scaled maximum error",
       max(abs(ad_gradient - fd) / pmax(1, abs(ad_gradient))), 1e-5)

# Native fits: independent marginal likelihood and conditional log-state modes
# at their saved diagonal process SDs, including the central near-zero SD.
native <- lapply(fit$areas, function(area) readRDS(paste0("output/fits/rep01_", area, ".rds")))
diagonal <- batch_gaussian(z, r[1], diag(fit$native_process_sd^2))
native_m <- do.call(cbind, lapply(native, function(x) x$estimates$log_estimate))
native_nll <- sum(vapply(native, function(x) x$optimizer$objective, numeric(1)))
record("diagonal native nll error", abs(diagonal$nll - native_nll), 1e-6)
record("diagonal native smoothed mean maximum error", max(abs(diagonal$mean - native_m)), 1e-8)
record("diagonal posterior cross-region covariance maximum",
       max(vapply(diagonal$covariance, function(V) max(abs(V[row(V) != col(V)])), numeric(1))), 1e-12)

# Check exact correlated lognormal moments using independent tensor Gaussian
# quadrature: standard-normal nodes from the probabilists' Hermite Jacobi matrix.
ng <- 9L
jac <- matrix(0, ng, ng)
jac[cbind(seq_len(ng - 1L), 2:ng)] <- sqrt(seq_len(ng - 1L))
jac <- jac + t(jac)
gh <- eigen(jac, symmetric = TRUE)
nodes <- gh$values
weights <- gh$vectors[1, ]^2
grid <- as.matrix(expand.grid(rep(list(seq_len(ng)), 3)))
normal_draw <- matrix(nodes[grid], nrow(grid), 3)
joint_weight <- apply(matrix(weights[grid], nrow(grid), 3), 1, prod)
mean_errors <- variance_errors <- off_diagonal_errors <- numeric(nrow(z))
for (tt in seq_len(nrow(z))) {
  V <- batch$covariance[[tt]]
  ev <- eigen(V, symmetric = TRUE)
  A <- ev$vectors %*% diag(sqrt(pmax(0, ev$values)), 3)
  log_b <- sweep(normal_draw %*% t(A), 2, batch$mean[tt, ], "+")
  biomass <- exp(log_b)
  total <- rowSums(biomass)
  m <- sum(joint_weight * total)
  variance <- sum(joint_weight * (total - m)^2)
  area_mean <- drop(crossprod(joint_weight, biomass))
  dev <- sweep(biomass, 2, area_mean, "-")
  cov_b <- crossprod(dev, dev * joint_weight)
  mean_errors[tt] <- abs(m - fit$totals$conditional_posterior_mean[tt])
  variance_errors[tt] <- abs(variance - fit$totals$conditional_posterior_sd[tt]^2)
  off_diagonal_errors[tt] <- abs(sum(cov_b[row(cov_b) != col(cov_b)]) -
                                fit$totals$off_diagonal_variance_contribution[tt])
}
record("correlated lognormal posterior mean quadrature maximum error", max(mean_errors), 1e-10)
record("correlated lognormal posterior variance quadrature maximum error", max(variance_errors), 1e-10)
record("correlated lognormal off-diagonal contribution quadrature maximum error", max(off_diagonal_errors), 1e-10)

# Covariance-space first-order conditions, unlike a Cholesky gradient, detect
# directions that add variance in the fitted process null space.
G <- batch$score
ee <- eigen(fit$Q, symmetric = TRUE)
U0 <- ee$vectors[, ee$values < max(ee$values) * 1e-6, drop = FALSE]
null_score <- t(U0) %*% G %*% U0
null_eigen <- eigen(null_score, symmetric = TRUE)$values
record("boundary null-space negative directional score", max(0, -min(null_eigen)), 1e-3)
record("boundary score times Q Frobenius norm", sqrt(sum((G %*% fit$Q)^2)), 1e-4)
# Explicit PSD perturbations in both null-space eigendirections and the active
# direction verify the analytic score over deterministic one-sided steps.
null_e <- eigen(null_score, symmetric = TRUE)
directions <- cbind(U0 %*% null_e$vectors, ee$vectors[, 1])
perturbation <- do.call(rbind, lapply(seq_len(ncol(directions)), function(j) {
  v <- directions[, j]
  D <- tcrossprod(v)
  score <- sum(G * D)
  do.call(rbind, lapply(c(1e-7, 1e-6, 1e-5), function(eps) {
    nll <- batch_gaussian(z, r[1], fit$Q + eps * D)$nll
    data.frame(direction = if (j <= ncol(U0)) paste0("null_", j) else "active",
               added_variance = eps, predicted_derivative = score,
               nll_increase = nll - batch$nll,
               finite_difference_derivative = (nll - batch$nll) / eps)
  }))
}))
record("boundary smallest null-space perturbation negative nll change",
       max(0, -min(perturbation$nll_increase[grepl("null", perturbation$direction)])), 1e-8)

# Original manifests remain intact. Exclude only the explicit, authorized
# document revisions and the validator source/output files refreshed with them.
authorized_local_revisions <- c(
  "report.qmd",
  "report.html",
  "README.md",
  "appendix_covariance/appendix.qmd",
  "R/verify_scenario.R",
  "appendix_covariance/validate_covariance.R",
  "output/scenario_validation.csv",
  "output/scenario_validation.txt",
  "appendix_covariance/output/independent_validation.csv",
  "appendix_covariance/output/independent_validation.txt"
)
# Finder metadata is outside the scientific preservation checks.
authorized_study_revisions <- c(
  ".DS_Store",
  "report.qmd",
  "report.html",
  "README.md",
  "study-outline.md"
)
protected <- read.csv("appendix_covariance/output/existing_scenario_hashes.csv")
protected <- protected[!protected$path %in% authorized_local_revisions, ]
current_hash <- unname(tools::md5sum(protected$path))
record("existing protected numerical file hash mismatches", sum(current_hash != protected$md5), 0)
baseline <- read.csv("provenance/baseline_hashes_before.csv")
baseline <- baseline[!baseline$baseline_relative_path %in% authorized_study_revisions, ]
baseline_current <- unname(tools::md5sum(file.path("../..", baseline$baseline_relative_path)))
record("prior protected numerical file hash mismatches", sum(baseline_current != baseline$md5), 0)

notes <- c("Independent covariance-aware REMA numerical validation", "",
           sprintf("Original manifests retained; %d scenario and %d prior files protected after explicit document/validator exceptions.", nrow(protected), nrow(baseline)),
           capture.output(print(checks, row.names = FALSE, digits = 10)), "",
           "Covariance-space score G, with d nll = trace(G dQ):",
           capture.output(print(G, digits = 10)),
           "Eigenvalues of G:", capture.output(print(eigen(G, symmetric = TRUE)$values, digits = 10)),
           "Null-space score eigenvalues (must be >= 0 at a PSD minimum):",
           capture.output(print(null_eigen, digits = 10)),
           "Deterministic PSD covariance perturbations:",
           capture.output(print(perturbation, row.names = FALSE, digits = 10)), "",
           paste("Protected scenario files:", nrow(protected)),
           paste("Protected baseline files:", nrow(baseline)), "",
           "A rank-one process covariance lies on the PSD boundary. Positive Cholesky",
           "Hessian eigenvalues and small Cholesky gradients do not establish regular",
           "covariance-parameter inference. The null-space scores support a local",
           "boundary minimum; they neither establish global optimality nor validate",
           "regular Wald intervals for covariance parameters. State and total moments",
           "are conditional on fitted Q and known observation variances.")
write.csv(checks, "appendix_covariance/output/independent_validation.csv", row.names = FALSE)
writeLines(notes, "appendix_covariance/output/independent_validation.txt")
cat(paste(notes, collapse = "\n"), "\n")
stopifnot(all(checks$passed))
