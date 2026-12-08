# Helper functions for the parametric simulation study (Section 4)
#
# Data-generating process, for marker j = 1, ..., J and trial m = 1, ..., M:
#   delta_{m,j}     = mu_j + tau_j * U_{m,j}
#   delta_hat_{m,j} = delta_{m,j} + sigma_{m,j} * E_{m,j}
# where E_{m,j} ~ N(0, 1) and U_{m,j} ~ N(0, 1) (normal random effects) or
# U_{m,j} = +/-1 with probability 1/2 each (two-point random effects, i.e.
# Reviewer 1's "+c/-c" example). Both have mean 0 and variance 1, so tau_j is
# always the between-trial SD. Optionally, U and E are equicorrelated (rho)
# across markers within blocks of size block_size.


# Standard normal M x J matrix, with optional equicorrelation `rho` between
# columns (markers) within consecutive blocks of `block_size` columns.
std_normal_matrix <- function(M, J, rho = 0, block_size = J) {
  Z <- matrix(rnorm(M * J), nrow = M, ncol = J)
  if (rho > 0) {
    block <- ceiling(seq_len(J) / block_size)
    shared <- matrix(rnorm(M * max(block)), nrow = M)[, block, drop = FALSE]
    Z <- sqrt(rho) * shared + sqrt(1 - rho) * Z
  }
  Z
}


# Simulate estimated trial-level surrogacy parameters.
#   mu    : scalar or length-J vector of pooled surrogacy parameters
#   tau   : scalar or length-J vector of between-trial SDs
#   sigma : scalar or length-M vector of within-trial SDs (known, as in the
#           method, which treats estimated within-trial variances as known)
# Returns a list with M x J matrices `delta` (estimates) and `sd`.
simulate_meta_data <- function(J, M, mu, tau, sigma,
                               re_dist = c("normal", "two_point"),
                               rho = 0, block_size = J) {
  re_dist <- match.arg(re_dist)

  U <- switch(re_dist,
    normal = std_normal_matrix(M, J, rho, block_size),
    two_point = {
      if (rho > 0) stop("Correlation is only implemented for normal random effects.")
      matrix(sample(c(-1, 1), M * J, replace = TRUE), nrow = M)
    }
  )
  E <- std_normal_matrix(M, J, rho, block_size)

  mu_mat <- matrix(rep_len(mu, J), nrow = M, ncol = J, byrow = TRUE)
  tau_mat <- matrix(rep_len(tau, J), nrow = M, ncol = J, byrow = TRUE)
  sd_mat <- matrix(rep_len(sigma, M), nrow = M, ncol = J)

  list(delta = mu_mat + tau_mat * U + sd_mat * E, sd = sd_mat)
}


# Fit the random-effects meta-analysis (REML + HKSJ) to each marker and return
# a J x 2 matrix of TOST p-values for the CI-based (p_ci) and PI-based (p_pi)
# tests. Data are generated beforehand in the main process, so results do not
# depend on the number of cores.
fit_markers <- function(delta, sd, epsilon, cores = 1) {
  fit_one <- function(j) {
    r <- SurrogateRank::delta.reml.meta(
      delta = delta[, j],
      sd.delta = sd[, j],
      epsilon = epsilon,
      alternative = "two.sided",
      test = "knha",
      meta.analysis.method = "RE"
    )$results
    c(p_ci = r$p, p_pi = r$p.pi)
  }
  out <- parallel::mclapply(seq_len(ncol(delta)), fit_one, mc.cores = cores)
  do.call(rbind, out)
}


# Proportion of p-values below each threshold in `alphas`.
rejection_rate <- function(p, alphas) {
  colMeans(outer(p, alphas, "<"), na.rm = TRUE)
}


# False discovery proportion and true positive proportion after
# Benjamini-Hochberg adjustment, Gamma = {j : p*_j < alpha}.
bh_fdp_tpp <- function(p, valid, alpha) {
  selected <- p.adjust(p, method = "BH") < alpha
  selected[is.na(selected)] <- FALSE
  c(fdp = sum(selected & !valid) / max(sum(selected), 1),
    tpp = sum(selected & valid) / max(sum(valid), 1))
}


# Run `cell_fun` over each row of `grid` (a data frame of settings), with one
# reproducible seed per row, and cache the combined results in `file`.
# `cell_fun` takes a one-row data frame and returns a data frame of results.
run_grid <- function(grid, cell_fun, file, seed, overwrite = FALSE) {
  if (file.exists(file) && !overwrite) {
    message("Loading cached results: ", file)
    return(readRDS(file))
  }
  set.seed(seed)
  seeds <- sample.int(.Machine$integer.max, nrow(grid))

  res <- lapply(seq_len(nrow(grid)), function(i) {
    message(sprintf("[%s] cell %d/%d", basename(file), i, nrow(grid)))
    set.seed(seeds[i])
    out <- cell_fun(grid[i, , drop = FALSE])
    cbind(grid[i, , drop = FALSE], out, row.names = NULL)
  })
  res <- dplyr::bind_rows(res)

  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  saveRDS(res, file)
  res
}
