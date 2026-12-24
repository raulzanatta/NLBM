# Example: NLBM modal co-clustering on simulated data
# Requires nlbm.R in the working directory and the packages pdfCluster, FNN.
source("nlbm.R")

# --- Data: 3 row groups x 2 column groups, Gaussian blocks with sd 1
set.seed(1)
n <- 60
p <- 30
mu <- matrix(c(0, 4, 8,             # block means: row = row group,
               2, 6, 10), 3, 2)     # column = column group
z_true <- sample(rep(1:3, length.out = n))
w_true <- sample(rep(1:2, length.out = p))
X <- mu[z_true, w_true] + matrix(rnorm(n * p), n, p)

# --- Estimation: K and L larger than needed, superfluous groups become empty
fit <- modal_coclustering(X, K = 5, L = 4, max_iter = 30, tol = 1e-3)

fit$K; fit$L                         # selected numbers of row and column groups
table(true = z_true, estimated = fit$z)
table(true = w_true, estimated = fit$w)
round(fit$h, 2)                      # block bandwidths
table(round(fit$modes, 2))           # final modes (after merging) and number of cells

# --- Plots
plot_elbo(fit)                       # ELBO per iteration

par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
plot_blocks(X, fit$z, fit$w, main = "data")
plot_blocks(fit$modes, fit$z, fit$w, main = "estimated modes")
par(mfrow = c(1, 1))

