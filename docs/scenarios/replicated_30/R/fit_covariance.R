# Multistart constrained maximum-likelihood covariance REMA.
# Attach library(RTMB) and source R/correlated_rema_rtmb.R before this file.
# All starts and repairs are
# deterministic; each data set retains the same six-parameter model.
# Positive variance is introduced only to initialize an optimizer; zero and
# reduced-rank process covariance estimates remain permitted final solutions.

covariance_batch_gaussian <- function(z, r, Q, initial_mean = 10,
                                      initial_variance = 1e6) {
  n <- nrow(z); p <- ncol(z)
  ee <- eigen(Q, symmetric = TRUE)
  stopifnot(min(ee$values) > -1e-10)
  q <- pmax(ee$values, 0); U <- ee$vectors
  zr <- z %*% U; mr <- drop(rep(initial_mean, p) %*% U)
  H <- outer(seq_len(n) - 1, seq_len(n) - 1, pmin)
  posterior_mean <- posterior_variance <- W <- matrix(NA_real_, n, p)
  score_trace <- numeric(p); nll <- 0
  for (j in seq_len(p)) {
    ch <- chol(r * diag(n) + q[j] * H)
    Mi <- chol2inv(ch); u <- rowSums(Mi)
    Ci <- Mi - tcrossprod(u) / (1 / initial_variance + sum(u))
    d <- zr[, j] - mr[j]; w <- drop(Ci %*% d)
    W[, j] <- w
    nll <- nll + (n * log(2 * pi) + 2 * sum(log(diag(ch))) +
      log1p(initial_variance * sum(u)) + sum(d * w)) / 2
    posterior_mean[, j] <- zr[, j] - r * w
    posterior_variance[, j] <- r - r^2 * diag(Ci)
    score_trace[j] <- sum(Ci * t(H)) / 2
  }
  G <- U %*% (diag(score_trace, p) - crossprod(W, H %*% W) / 2) %*% t(U)
  list(nll = nll, mean = posterior_mean %*% t(U),
    covariance = lapply(seq_len(n), function(tt)
      U %*% diag(posterior_variance[tt, ], p) %*% t(U)),
    score = (G + t(G)) / 2, process_eigen = ee)
}

covariance_kkt <- function(Q, G) {
  ee <- eigen(Q, symmetric = TRUE)
  cutoff <- max(1e-12, max(ee$values) * 1e-6)
  U0 <- ee$vectors[, ee$values <= cutoff, drop = FALSE]
  null_eigen <- if (ncol(U0)) eigen(crossprod(U0, G %*% U0),
                                  symmetric = TRUE) else NULL
  list(rank = sum(ee$values > cutoff),
    min_process_eigenvalue = min(ee$values),
    min_score_eigenvalue = min(eigen(G, symmetric = TRUE, only.values = TRUE)$values),
    null_score_violation = if (ncol(U0)) max(0, -min(null_eigen$values)) else 0,
    score_times_Q_norm = sqrt(sum((G %*% Q)^2)),
    descent_direction = if (ncol(U0)) drop(U0 %*% null_eigen$vectors[, ncol(U0)]) else NULL)
}

fit_covariance_ordered <- function(index, cv, native_sd, id = "") {
  started <- proc.time()[3]
  stopifnot(is.matrix(index), ncol(index) == 3L,
    is.matrix(cv), identical(dim(index), dim(cv)),
    length(native_sd) == 3L, all(is.finite(native_sd)), all(native_sd >= 0))
  obs_variance <- log1p((cv + 1e-7)^2)
  # Independent validation below uses the common observation variance in this
  # experimental design. The unchanged Kalman model supports arbitrary CVs.
  stopifnot(max(obs_variance) - min(obs_variance) < 1e-14)
  lower <- c(rep(0, 3), rep(-Inf, 3))
  obj <- make_correlated_rema(index, cv, diag(0.1^2, 3))
  to_Q <- function(par) process_covariance(list(q_diag = par[1:3], q_lower = par[4:6]))
  from_Q <- function(Q) unlist(parameters_from_Q(Q), use.names = FALSE)
  projected_gradient <- function(par, gr = drop(obj$gr(par))) {
    gr[par <= lower + 1e-10 & gr > 0] <- 0
    gr
  }
  polish <- function(opt, label) {
    trace <- data.frame(start = character(), iteration = integer(), nll = numeric(),
                        max_projected_gradient = numeric(), hessian_regularized = logical())
    for (iteration in 0:15) {
      p <- opt$par; g <- drop(obj$gr(p)); pg <- projected_gradient(p, g)
      trace[nrow(trace) + 1L, ] <- list(label, iteration, obj$fn(p), max(abs(pg)), FALSE)
      if (max(abs(pg)) < 1e-7 || iteration == 15L) break
      free <- which(!(p <= lower + 1e-10 & g > 0))
      if (!length(free)) break
      H <- obj$he(p)[free, free, drop = FALSE]
      eh <- eigen((H + t(H)) / 2, symmetric = TRUE)
      floor <- max(1e-7, max(abs(eh$values)) * 1e-9)
      trace$hessian_regularized[nrow(trace)] <- any(eh$values < floor)
      step <- numeric(length(p))
      step[free] <- drop(eh$vectors %*%
        (drop(crossprod(eh$vectors, g[free])) / pmax(eh$values, floor)))
      accepted <- FALSE
      for (fraction in 2^-(0:24)) {
        candidate <- pmax(lower, p - fraction * step)
        value <- obj$fn(candidate)
        cpg <- projected_gradient(candidate)
        if (is.finite(value) && value <= obj$fn(p) + 1e-10 &&
            max(abs(cpg)) < max(abs(pg))) {
          opt$par <- candidate; opt$objective <- value; accepted <- TRUE; break
        }
      }
      if (!accepted) break
    }
    list(opt = opt, trace = trace)
  }
  start_Q <- list(isotropic = diag(0.1^2, 3),
    native_diagonal = diag(pmax(native_sd, 1e-6)^2))
  for (pair in list(c(1, 2), c(1, 3), c(2, 3))) for (rho in c(-0.8, 0.8)) {
    Q <- diag(0.1^2, 3)
    Q[pair[1], pair[2]] <- Q[pair[2], pair[1]] <- rho * 0.1^2
    start_Q[[paste0("pair_", paste(pair, collapse = ""), "_", rho)]] <- Q
  }
  optimizers <- list(); traces <- list(); records <- list()
  add_fit <- function(label, start) {
    initial <- tryCatch(nlminb(start, obj$fn, obj$gr, lower = lower,
      control = list(iter.max = 2000, eval.max = 3000, rel.tol = 1e-11,
                     x.tol = 1e-10)), error = function(e)
        list(par = start, objective = Inf, convergence = 999L,
             message = conditionMessage(e), iterations = 0L))
    polished <- if (is.finite(initial$objective)) polish(initial, label) else
      list(opt = initial, trace = data.frame())
    opt <- polished$opt
    optimizers[[label]] <<- list(initial = initial, final = opt)
    traces[[label]] <<- polished$trace
    records[[label]] <<- data.frame(start = label, initial_nll = initial$objective,
      initial_convergence = initial$convergence, initial_message = initial$message,
      initial_max_gradient = max(abs(obj$gr(initial$par))),
      nll = opt$objective, max_gradient = max(abs(obj$gr(opt$par))),
      max_projected_gradient = max(abs(projected_gradient(opt$par))),
      polish_steps = max(0L, nrow(polished$trace) - 1L), stringsAsFactors = FALSE)
    invisible(opt)
  }
  for (label in names(start_Q)) add_fit(label, from_Q(start_Q[[label]]))
  # Q=0 is included explicitly, but covariance-space scores decide whether it
  # qualifies as a minimum; its automatically zero Cholesky gradient is weaker.
  zero <- list(par = rep(0, 6), objective = obj$fn(rep(0, 6)), convergence = 0L,
               message = "Explicit zero covariance candidate", iterations = 0L)
  optimizers$zero_covariance <- list(initial = zero, final = zero)
  records$zero_covariance <- data.frame(start = "zero_covariance", initial_nll = zero$objective,
    initial_convergence = 0L, initial_message = zero$message, initial_max_gradient = 0,
    nll = zero$objective, max_gradient = 0, max_projected_gradient = 0,
    polish_steps = 0L, stringsAsFactors = FALSE)
  repair_count <- 0L
  for (attempt in 0:6) {
    best <- names(which.min(vapply(optimizers, function(x) x$final$objective, numeric(1))))
    opt <- optimizers[[best]]$final; Q <- to_Q(opt$par)
    batch <- covariance_batch_gaussian(log(index), obs_variance[1], Q)
    kkt <- covariance_kkt(Q, batch$score)
    if (kkt$null_score_violation <= 1e-3 || attempt == 6L) break
    # A negative null-space score proves that adding variance can lower nll.
    # Use a deterministic decreasing line search along that direction, then
    # return all six Cholesky parameters to the original optimizer.
    D <- tcrossprod(kkt$descent_direction)
    sizes <- c(1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7)
    candidates <- lapply(sizes, function(s) Q + s * D + diag(1e-12, 3))
    values <- vapply(candidates, function(q)
      covariance_batch_gaussian(log(index), obs_variance[1], q)$nll, numeric(1))
    jj <- which.min(values)
    if (values[jj] >= opt$objective - 1e-10) break
    repair_count <- repair_count + 1L
    add_fit(paste0("PSD_score_repair_", repair_count), from_Q(candidates[[jj]]))
  }
  gradient <- drop(obj$gr(opt$par)); pg <- projected_gradient(opt$par, gradient)
  hessian <- obj$he(opt$par)
  heig <- eigen((hessian + t(hessian)) / 2, symmetric = TRUE)$values
  filt <- regional_filter(log(index), obs_variance, Q)
  smooth <- regional_smoother(filt)
  colnames(smooth$mean) <- colnames(index)
  process_sd <- sqrt(diag(Q))
  correlation <- Q / outer(process_sd, process_sd)
  correlation[outer(process_sd, process_sd) < 1e-12] <- NA_real_
  nll_error <- abs(batch$nll - opt$objective)
  mean_error <- max(abs(batch$mean - smooth$mean))
  variance_error <- max(vapply(seq_len(nrow(index)), function(t)
    max(abs(batch$covariance[[t]] - smooth$covariance[[t]])), numeric(1)))
  finite <- all(is.finite(smooth$mean)) && all(is.finite(Q)) && is.finite(opt$objective)
  # PSD first-order conditions and independent batch checks determine numerical
  # usability. Original nlminb codes remain available even after a valid polish.
  valid <- finite && max(abs(pg)) < 1e-4 && kkt$null_score_violation <= 1e-3 &&
    kkt$score_times_Q_norm <= 1e-4 && kkt$min_score_eigenvalue >= -1e-3 &&
    nll_error < 1e-6 && mean_error < 1e-7 &&
    variance_error < 1e-9
  starts <- do.call(rbind, records); rownames(starts) <- NULL
  starts$selected <- starts$start == best
  initial <- optimizers[[best]]$initial
  diagnostics <- data.frame(id = id, selected_start = best, nll = opt$objective,
    initial_optimizer_status = initial$convergence,
    initial_optimizer_message = initial$message, initial_nll = initial$objective,
    initial_max_gradient = max(abs(obj$gr(initial$par))),
    polish_improvement = initial$objective - opt$objective,
    max_abs_gradient = max(abs(gradient)), max_abs_projected_gradient = max(abs(pg)),
    process_rank = kkt$rank, min_process_eigenvalue = kkt$min_process_eigenvalue,
    min_score_eigenvalue = kkt$min_score_eigenvalue,
    null_score_violation = kkt$null_score_violation,
    score_times_Q_norm = kkt$score_times_Q_norm,
    hessian_positive_definite = min(heig) > 0, covariance_boundary = kkt$rank < 3,
    valid_fit = valid, finite_fit = finite, n_starts = nrow(starts),
    successful_initial_starts = sum(starts$initial_convergence == 0),
    start_objective_range = diff(range(starts$nll[is.finite(starts$nll)])),
    PSD_score_repairs = repair_count, batch_nll_error = nll_error,
    batch_mean_error = mean_error, batch_covariance_error = variance_error,
    elapsed_seconds = unname(proc.time()[3] - started), stringsAsFactors = FALSE)
  list(mean = smooth$mean, covariance = smooth$covariance, Q = Q,
    correlation = correlation, process_sd = process_sd, diagnostics = diagnostics,
    starts = starts, trace = do.call(rbind, traces), optimizer = opt,
    initial_optimizer = initial, all_optimizers = optimizers,
    parameters = list(q_diag = opt$par[1:3], q_lower = opt$par[4:6]),
    gradient = gradient, hessian = hessian, covariance_score = batch$score)
}


# Relabeling regions leaves the likelihood and all six covariance parameters
# unchanged. It can greatly improve Cholesky conditioning when an early region
# has zero process variance or the first two regions are nearly collinear.
# Refit flagged cases in every other regional order, retaining all diagnostics.
# Returned matrices always use the input order; parameter_order identifies the
# coordinates used by the selected optimizer's six Cholesky parameters.
fit_covariance_batch <- function(index, cv, native_sd, id = "") {
  orders <- list(c(1L,2L,3L), c(1L,3L,2L), c(2L,1L,3L),
                 c(2L,3L,1L), c(3L,1L,2L), c(3L,2L,1L))
  fits <- list(fit_covariance_ordered(index, cv, native_sd, id))
  used <- orders[1L]
  if (!fits[[1]]$diagnostics$valid_fit) {
    for (j in 2:6) {
      ord <- orders[[j]]
      fits[[j]] <- fit_covariance_ordered(index[,ord,drop=FALSE],
        cv[,ord,drop=FALSE], native_sd[ord], id)
      used[[j]] <- ord
    }
  }
  objectives <- vapply(fits, function(f) f$optimizer$objective, numeric(1))
  valid <- vapply(fits, function(f) f$diagnostics$valid_fit, logical(1))
  candidate <- which(valid & objectives <= min(objectives) + 1e-7)
  selected <- if (length(candidate)) candidate[which.min(objectives[candidate])] else which.min(objectives)
  f <- fits[[selected]]; ord <- used[[selected]]; inverse <- order(ord)
  f$mean <- f$mean[,inverse,drop=FALSE]
  f$covariance <- lapply(f$covariance,function(V) V[inverse,inverse,drop=FALSE])
  f$Q <- f$Q[inverse,inverse,drop=FALSE]
  f$correlation <- f$correlation[inverse,inverse,drop=FALSE]
  f$process_sd <- f$process_sd[inverse]
  f$covariance_score <- f$covariance_score[inverse,inverse,drop=FALSE]
  f$parameter_order <- ord
  f$diagnostics$regional_order <- paste(ord,collapse="-")
  f$diagnostics$regional_order_attempts <- length(fits)
  f$diagnostics$original_order_valid <- fits[[1]]$diagnostics$valid_fit
  f$diagnostics$original_order_nll <- objectives[1]
  f$diagnostics$order_refit_improvement <- objectives[1] - objectives[selected]
  f$diagnostics$total_n_starts <- sum(vapply(fits,function(x)nrow(x$starts),integer(1)))
  f$diagnostics$elapsed_seconds <- sum(vapply(fits,function(x)x$diagnostics$elapsed_seconds,numeric(1)))
  f$order_diagnostics <- do.call(rbind,lapply(seq_along(fits),function(j) {
    d <- fits[[j]]$diagnostics; d$regional_order <- paste(used[[j]],collapse="-"); d
  }))
  f$starts <- do.call(rbind,lapply(seq_along(fits),function(j) {
    d <- fits[[j]]$starts; d$regional_order <- paste(used[[j]],collapse="-")
    d$selected <- d$selected & j==selected; d
  }))
  f$trace <- do.call(rbind,lapply(seq_along(fits),function(j) {
    d <- fits[[j]]$trace; d$regional_order <- paste(used[[j]],collapse="-"); d
  }))
  f$all_order_optimizers <- lapply(fits, function(x) x$all_optimizers)
  f
}
