# ================================================================
# NLBM: nonparametric latent block model, modal co-clustering
#
# Main function: modal_coclustering(X, K, L, ...)
#
# Each iteration:
#   M-step (proportions and bandwidths): on the hard partition,
#       pi_k = n_k / n, rho_l = d_l / d, and h_kl by penalised
#       leave-one-out likelihood; block KDEs on the hard blocks
#   M-step (positions): ascent, average of the block mean-shift steps
#       weighted by tau_ik * gamma_jl / h_kl^2
#   E-step (partitions): variational E-step at the current positions,
#       first tau, then gamma
#
# Required packages: pdfCluster, FNN
# ================================================================

for (pkg in c("pdfCluster", "FNN"))
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("package '", pkg, "' is required: install.packages(\"", pkg, "\")")


# ---------------------------------------------------------------
# Block bandwidth (M-step)
# ---------------------------------------------------------------
estimate_block_bandwidth <- function(X, in_block, lambda = log(nrow(X) * ncol(X)),
                                     h_range_factor = c(0.1, 5), LOOCV = TRUE) {
  block_data <- X[in_block]
  n_b <- length(block_data)

  # too few or constant values: criterion undefined
  if (n_b < 2 || sd(block_data) == 0) return(list(h = 0.1, crit = NA))

  h_silverman <- 1.06 * sd(block_data) * n_b^(-1/5)

  scale2 <- var(as.vector(X))
  penalty_curvature <- function(h) {
    step <- h / 4
    grid <- seq(min(block_data) - 4 * h, max(block_data) + 4 * h, by = step)
    diffs_mat <- outer(grid, block_data, "-")
    k_mat <- exp(-0.5 * diffs_mat^2 / h^2) / (h * sqrt(2 * pi))
    f_sec_vec <- rowMeans(k_mat * (diffs_mat^2 - h^2) / h^4)
    scale2 * sum(f_sec_vec[f_sec_vec > 0]) * step
  }

  dists_sq <- outer(block_data, block_data, "-")^2

  objective_fun <- function(h) {
    s <- rowSums(exp(-0.5 * dists_sq / h^2))
    if (LOOCV) {
      f_hat <- (s - 1) / ((n_b - 1) * h * sqrt(2 * pi))   # remove K(0) = 1
    } else {
      f_hat <- s / (n_b * h * sqrt(2 * pi))
    }
    sum(log(f_hat + 1e-10)) - lambda * penalty_curvature(h)
  }

  opt <- optimize(f = objective_fun, interval = h_silverman * h_range_factor,
                  maximum = TRUE)
  list(h = opt$maximum, crit = opt$objective)
}


# ---------------------------------------------------------------
# KDE of one block, evaluated at every cell of Y
# ---------------------------------------------------------------
get_block_density <- function(Y, block_samples, h) {
  if (length(block_samples) < 2) return(matrix(1 / nrow(Y), nrow(Y), ncol(Y)))
  dens <- matrix(0, nrow(Y), ncol(Y))
  for (val in block_samples) dens <- dens + dnorm(Y, mean = val, sd = h)
  dens / length(block_samples)
}


# ---------------------------------------------------------------
# M-step (positions): weighted average of the block mean-shift steps
# ---------------------------------------------------------------
mean_shift_step <- function(X, Y, tau, gamma, H_vals, z_idx, w_idx) {
  n <- nrow(X); d <- ncol(X); K <- ncol(tau); L <- ncol(gamma)
  numerator   <- matrix(0, n, d)
  denominator <- matrix(0, n, d)

  for (k in 1:K) {
    for (l in 1:L) {
      h <- H_vals[k, l]
      if (h <= 0) next
      rows_k <- which(z_idx == k)
      cols_l <- which(w_idx == l)
      if (length(rows_k) * length(cols_l) < 2) next

      samples <- as.vector(X[rows_k, cols_l])
      # kw[c, s]: cell c (Y unrolled by column) against block sample s
      kw <- dnorm(outer(as.vector(Y), samples, "-"), mean = 0, sd = h)
      B <- rowSums(kw)
      M_kl <- ifelse(B > 0, as.vector(kw %*% samples) / B, as.vector(Y))

      weight_block <- as.vector(outer(tau[, k], gamma[, l])) / h^2
      numerator   <- numerator   + weight_block * M_kl
      denominator <- denominator + weight_block
    }
  }
  ifelse(denominator > 0, numerator / denominator, Y)
}


# ---------------------------------------------------------------
# E-step (partitions), in log scale: first tau with the current gamma,
# then gamma with the updated tau.
# Also returns log_F[i, j, k, l] = log f_kl(y_ij), used by the ELBO.
# ---------------------------------------------------------------
e_step <- function(X, Y, gamma, pi_k, rho_l, H_vals, z_idx, w_idx) {
  n <- nrow(X); d <- ncol(X); K <- length(pi_k); L <- length(rho_l)
  log_F <- array(0, dim = c(n, d, K, L))
  for (k in 1:K) for (l in 1:L) {
    samples <- X[z_idx == k, w_idx == l]
    log_F[, , k, l] <- log(get_block_density(Y, samples, H_vals[k, l]) + 1e-10)
  }

  # log tau_ik = log pi_k + sum_j sum_l gamma_jl log f_kl(y_ij)
  tau <- matrix(0, n, K)
  for (i in 1:n) {
    for (k in 1:K) {
      row_score <- log(pi_k[k])
      for (j in 1:d) row_score <- row_score + sum(gamma[j, ] * log_F[i, j, k, ])
      tau[i, k] <- row_score
    }
    tau[i, ] <- exp(tau[i, ] - max(tau[i, ])) / sum(exp(tau[i, ] - max(tau[i, ])))
  }

  # log gamma_jl = log rho_l + sum_i sum_k tau_ik log f_kl(y_ij)
  for (j in 1:d) {
    for (l in 1:L) {
      col_score <- log(rho_l[l])
      for (i in 1:n) col_score <- col_score + sum(tau[i, ] * log_F[i, j, , l])
      gamma[j, l] <- col_score
    }
    gamma[j, ] <- exp(gamma[j, ] - max(gamma[j, ])) / sum(exp(gamma[j, ] - max(gamma[j, ])))
  }
  list(tau = tau, gamma = gamma, log_F = log_F)
}


# ---------------------------------------------------------------
# ELBO
# F = sum_ik tau log pi + sum_jl gamma log rho + sum_ijkl tau gamma log f_kl
#     + H(tau) + H(gamma),   log_F[i, j, k, l] = log f_kl at the evaluation point
# ---------------------------------------------------------------
compute_elbo <- function(tau, gamma, pi_k, rho_l, log_F) {
  K <- ncol(tau); L <- ncol(gamma)
  xlogy <- function(a, b) ifelse(a > 0, a * log(b), 0)
  e <- sum(xlogy(tau, matrix(pi_k, nrow(tau), K, byrow = TRUE))) +
       sum(xlogy(gamma, matrix(rho_l, nrow(gamma), L, byrow = TRUE))) -
       sum(xlogy(tau, tau)) - sum(xlogy(gamma, gamma))
  for (k in 1:K) for (l in 1:L) e <- e + sum(outer(tau[, k], gamma[, l]) * log_F[, , k, l])
  e
}


# ---------------------------------------------------------------
# Post-processing of the matrix of estimated modes (does not change the
# partitions): modes closer than merge.tol * IQR(data) are merged
# (hierarchical clustering); modes reached by at most min.mode.size *
# (number of cells) cells are absorbed into the nearest mode--> credits to kms in ks package
# Returns the n x p matrix of the mode of each cell.
# ---------------------------------------------------------------
merge_modes_cells <- function(data, mode_stimate, merge.tol = 0.1, min.mode.size = 0.01) {
  mode_stimate <- c(mode_stimate)                     # unrolled by column

  mode.tree <- hclust(dist(mode_stimate))
  clust.label <- cutree(mode.tree, h = merge.tol * IQR(data))
  mode.val <- by(mode_stimate, INDICES = clust.label, FUN = mean)
  mode.val <- t(sapply(mode.val, FUN = identity))

  cluster.temp <- clust.label
  sizeclust.temp <- length(unique(cluster.temp))
  mode.temp <- mode.val
  min.cells <- min.mode.size * (nrow(data) * ncol(data))

  while (any(table(cluster.temp) <= min.cells) & sizeclust.temp > 1) {
    nclust.table <- table(cluster.temp)
    small.clust.ind <- which.min(nclust.table)
    if (nclust.table[small.clust.ind] <= min.cells) {
      mm <- matrix(mode.temp, nrow = sizeclust.temp)
      nearest.clust.ind <- FNN::get.knnx(mm, mm, k = 2)$nn.index[small.clust.ind, 2]
      merge.label <- cluster.temp
      cluster.temp[merge.label == small.clust.ind] <- nearest.clust.ind
      mode.temp <- mode.temp[sort(unique(cluster.temp))]
      cluster.temp <- as.numeric(factor(cluster.temp))   # relabel 1, 2, ...
      sizeclust.temp <- length(unique(cluster.temp))
    }
  }
  matrix(mode.temp[cluster.temp], byrow = FALSE, ncol = ncol(data), nrow = nrow(data))
}


# ---------------------------------------------------------------
# modal_coclustering: NLBM estimation
#
# X        numeric n x p matrix
# K, L     initial numbers of row and column groups (upper bounds: groups
#          that become empty are dropped)
# max_iter, tol   maximum iterations and convergence tolerance
# lambda   weight of the curvature penalty in the bandwidth choice, the same
#          for all blocks; default log(n p), by analogy with BIC
# ini      "kmeans", "random", or an initial partition list(z = , w = )
# LOOCV    leave-one-out likelihood for the bandwidths (default TRUE)
# check.final.modes  modal self-consistency check: at the final density,
#          ascent and E-step are repeated starting from the data X; the
#          partition reached is compared with the returned one (ARI).
#          It does not change the result.
# max.restarts  if > 0, runs the check and, if the partition reached from
#          the data differs from the final one, restarts from X with that
#          partition, at most max.restarts times
# merge.tol, min.mode.size  post-processing of the modes (merge_modes_cells)
# verbose  print progress messages
#
# Value: list with tau, gamma, z, w,
#   modes (n x p matrix of the cell modes), h (block bandwidths), K, L,
#   pi, rho, log_lik (ELBO per iteration), elbo_X (ELBO at the data),
#   crit_h, changes (labels changed per iteration), check, restarts,
#   converged
# ---------------------------------------------------------------
modal_coclustering <- function(X, K, L, max_iter = 50, tol = 1e-4,
                               lambda = log(nrow(X) * ncol(X)), ini = "kmeans",
                               LOOCV = TRUE, check.final.modes = FALSE,
                               max.restarts = 0, merge.tol = 0.1,
                               min.mode.size = 0.01, verbose = TRUE) {
  X <- as.matrix(X)
  if (max.restarts > 0) check.final.modes <- TRUE
  n <- nrow(X)
  d <- ncol(X)

  # initial hard partitions
  if (is.list(ini)) {
    z <- ini$z
    w <- ini$w
  } else if (ini == "kmeans") {
    z <- kmeans(X, K)$cluster
    w <- kmeans(t(X), L)$cluster
  } else {
    z <- sample(1:K, n, replace = TRUE)
    w <- sample(1:L, d, replace = TRUE)
  }

  tau <- 1 * outer(z, 1:K, "==")
  gamma <- 1 * outer(w, 1:L, "==")
  log_lik_history <- numeric(max_iter)
  crit_h_history <- numeric(max_iter)     # bandwidth criterion, summed over blocks
  changes_history <- matrix(0L, max_iter, 2, dimnames = list(NULL, c("rows", "cols")))
  Y <- X                                  # positions (ascending towards the modes)
  converged <- FALSE

  for (it in 1:max_iter) {
    if (verbose) message("iteration ", it)
    old_tau <- tau
    old_gamma <- gamma
    old_Y <- Y

    # A. M-step (proportions and bandwidths) on the hard partition;
    #    empty groups get proportion 0 and are never chosen again;
    #    blocks with fewer than 2 cells keep h = 0.1
    H_vals <- matrix(0.1, K, L)
    crit_h <- 0
    z_idx <- apply(tau, 1, which.max)
    w_idx <- apply(gamma, 1, which.max)
    pi_k <- tabulate(z_idx, K) / n
    rho_l <- tabulate(w_idx, L) / d

    for (k in 1:K) {
      for (l in 1:L) {
        in_block <- outer(z_idx == k, w_idx == l, "&")
        if (sum(in_block) < 2) next
        bw <- estimate_block_bandwidth(X, in_block, lambda = lambda, LOOCV = LOOCV)
        H_vals[k, l] <- bw$h
        if (!is.na(bw$crit)) crit_h <- crit_h + bw$crit   # constant blocks excluded
      }
    }
    crit_h_history[it] <- crit_h

    # B. M-step (positions): mean shift, with Y, tau, gamma of iteration t-1
    Y <- mean_shift_step(X, old_Y, old_tau, old_gamma, H_vals, z_idx, w_idx)

    # C. E-step (partitions) at the updated positions
    es <- e_step(X, Y, gamma, pi_k, rho_l, H_vals, z_idx, w_idx)
    tau <- es$tau; gamma <- es$gamma; log_F <- es$log_F
    changes_history[it, ] <- c(sum(apply(tau, 1, which.max) != z_idx),
                               sum(apply(gamma, 1, which.max) != w_idx))
    log_lik_history[it] <- compute_elbo(tau, gamma, pi_k, rho_l, log_F)

    # convergence: hard partition unchanged; positions, tau, gamma stable
    scale_Y <- sd(as.vector(X))
    if (all(changes_history[it, ] == 0) & mean(abs(Y - old_Y)) / scale_Y < tol &
        mean(abs(tau - old_tau)) < tol & mean(abs(gamma - old_gamma)) < tol) {
      converged <- TRUE
      if (verbose) message("converged at iteration ", it)
      break
    }
  }
  if (!converged)
    warning("no convergence in ", max_iter, " iterations (see changes for partition cycles)")

  z_final <- apply(tau, 1, which.max)
  w_final <- apply(gamma, 1, which.max)

  # modal self-consistency check: ascent from X at the final density
  # (hard blocks z_idx, w_idx, proportions and bandwidths of the last iteration)
  check <- NULL
  if (check.final.modes) {
    if (verbose) message("checking final modes: ascent from the data at fixed density")
    Yc <- X; pc <- pi_k; rc <- rho_l
    es <- e_step(X, Yc, gamma, pc, rc, H_vals, z_idx, w_idx)
    tc <- es$tau; gc_ <- es$gamma
    for (itc in 1:max_iter) {
      old_Yc <- Yc; old_tc <- tc; old_gc <- gc_
      Yc <- mean_shift_step(X, old_Yc, old_tc, old_gc, H_vals, z_idx, w_idx)
      es <- e_step(X, Yc, gc_, pc, rc, H_vals, z_idx, w_idx)
      tc <- es$tau; gc_ <- es$gamma
      if (mean(abs(Yc - old_Yc)) / sd(as.vector(X)) < tol & mean(abs(tc - old_tc)) < tol &
          mean(abs(gc_ - old_gc)) < tol) break
    }
    z_check <- apply(tc, 1, which.max)
    w_check <- apply(gc_, 1, which.max)
    # ARI; if both partitions have a single group they coincide (ARI = 1)
    ari <- function(a, b) {
      if (length(unique(a)) == 1 && length(unique(b)) == 1) return(1)
      pdfCluster::adj.rand.index(a, b)
    }
    # labels in the numbering of the returned groups (NA: group not in the result)
    check <- list(z = match(z_check, which(tabulate(z_final, K) > 0)),
                  w = match(w_check, which(tabulate(w_final, L) > 0)),
                  ari_rows = ari(z_check, z_final),
                  ari_cols = ari(w_check, w_final),
                  iter = itc)
  }

  # ELBO at the data (positions X), to compare different solutions,
  # with the density (proportions and KDEs) of the final partition
  pi_k <- tabulate(z_final, K) / n
  rho_l <- tabulate(w_final, L) / d
  lF <- array(0, dim = c(n, d, K, L))
  for (k in 1:K) for (l in 1:L)
    lF[, , k, l] <- log(get_block_density(X, X[z_final == k, w_final == l], H_vals[k, l]) + 1e-10)
  elbo_X <- compute_elbo(tau, gamma, pi_k, rho_l, lF)

  Y <- merge_modes_cells(X, Y, merge.tol = merge.tol, min.mode.size = min.mode.size)

  # groups that are non-empty in the MAP partitions survive
  whichk <- which(tabulate(z_final, K) > 0)
  whichl <- which(tabulate(w_final, L) > 0)
  z <- if (length(whichk) > 1) apply(tau[, whichk], 1, which.max) else rep(1L, n)
  w <- if (length(whichl) > 1) apply(gamma[, whichl], 1, which.max) else rep(1L, d)

  res <- list(tau = tau[, whichk], gamma = gamma[, whichl], z = z, w = w, modes = Y,
              h = H_vals[whichk, whichl], K = length(whichk), L = length(whichl),
              log_lik = log_lik_history[1:it], pi = pi_k[whichk], rho = rho_l[whichl],
              elbo_X = elbo_X, crit_h = crit_h_history[1:it],
              changes = changes_history[1:it, , drop = FALSE],
              check = check, restarts = NULL, converged = converged)

  # restart from the partition of the check, if different from the final one
  if (check.final.modes)
    res$restarts <- data.frame(ari_rows = check$ari_rows, ari_cols = check$ari_cols)
  if (max.restarts > 0 && min(check$ari_rows, check$ari_cols) < 1 - 1e-10) {
    if (verbose) message("final modes check failed: restarting from the partition reached from the data")
    zr <- as.integer(factor(z_check)); wr <- as.integer(factor(w_check))
    res2 <- modal_coclustering(X, max(zr), max(wr), max_iter = max_iter, tol = tol,
                               lambda = lambda, ini = list(z = zr, w = wr), LOOCV = LOOCV,
                               check.final.modes = TRUE, max.restarts = max.restarts - 1,
                               merge.tol = merge.tol, min.mode.size = min.mode.size,
                               verbose = verbose)
    res2$restarts <- rbind(res$restarts, res2$restarts)
    return(res2)
  }
  res
}


# ================================================================
# Optional plotting functions (not needed for the estimation)
# ================================================================

# ELBO per iteration
plot_elbo <- function(fit) {
  plot(fit$log_lik, type = "b", xlab = "iteration", ylab = "ELBO", pch = 20)
}

# heatmap of a matrix (data X or fit$modes) with rows and columns ordered by
# group z, w; ... passed to image(), e.g. zlim
plot_blocks <- function(M, z, w, main = "", col = terrain.colors(100), ...) {
  image(1:nrow(M), 1:ncol(M), M[order(z), order(w)], main = main,
        xlab = "rows", ylab = "columns", col = col, ...)
}

# estimated marginal density: f(x) = sum_kl pi_k rho_l f_kl(x; h_kl)
plot_nlbm_density <- function(fit, X, grid_n = 512, add = FALSE, ...) {
  X <- as.matrix(X)
  pi_k  <- tabulate(fit$z, nbins = fit$K) / nrow(X)
  rho_l <- tabulate(fit$w, nbins = fit$L) / ncol(X)
  h <- matrix(fit$h, fit$K, fit$L)
  r <- range(X)
  grid <- seq(r[1] - 0.05 * diff(r), r[2] + 0.05 * diff(r), length.out = grid_n)
  f_agg <- numeric(grid_n)
  for (k in 1:fit$K) for (l in 1:fit$L) {
    block_data <- as.vector(X[fit$z == k, fit$w == l])
    if (length(block_data) < 2 || h[k, l] <= 0) next
    f_agg <- f_agg + pi_k[k] * rho_l[l] *
      pdfCluster::kepdf(block_data, h = h[k, l], eval.points = grid)@estimate
  }
  if (add) lines(grid, f_agg, ...)
  else plot(grid, f_agg, type = "l", xlab = "x", ylab = expression(hat(f)(x)), ...)
  invisible(list(grid = grid, density = f_agg))
}
