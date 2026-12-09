# Helper functions for the simulation study (Section 4)
#
# Trial-level data-generating process (simulate_meta_data), for marker j = 1, ..., J and trial m = 1, ..., M:
#   delta_{m,j}     = mu_j + tau_j * U_{m,j}
#   delta_hat_{m,j} = delta_{m,j} + sigma_{m,j} * E_{m,j}
# where U_{m,j}, E_{m,j} ~ N(0, 1), so tau_j is the between-trial SD.
# Optionally, U and E are equicorrelated (rho) across markers within blocks of
# size block_size. For robustness checks, U can instead follow a non-normal
# distribution standardised to mean 0 and variance 1 (re_dist).


# Standard normal M x J matrix, with optional equicorrelation `rho` between
# columns (markers) in the same block. Blocks are consecutive groups of
# `block_size` columns, unless a vector of block ids `block` is given.
std_normal_matrix <- function(M, J, rho = 0, block_size = J,
                              block = ceiling(seq_len(J) / block_size)) {
  Z <- matrix(rnorm(M * J), nrow = M, ncol = J)
  if (rho > 0) {
    block <- match(block, unique(block)) # ids 1, ..., number of blocks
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
#   re_dist : distribution of the standardised random effects U:
#           "normal", "skewed" (Exp(1) - 1, skewness 2) or
#           "heavy" (t_3 / sqrt(3), infinite kurtosis); non-normal only with rho = 0
# Returns a list with M x J matrices `delta` (estimates) and `sd`.
simulate_meta_data <- function(J, M, mu, tau, sigma, rho = 0, block_size = J,
                               re_dist = c("normal", "skewed", "heavy")) {
  re_dist <- match.arg(re_dist)
  if (re_dist != "normal" && rho > 0) stop("Non-normal random effects require rho = 0.")
  U <- switch(re_dist,
    normal = std_normal_matrix(M, J, rho, block_size),
    skewed = matrix(rexp(M * J) - 1, nrow = M, ncol = J),
    heavy  = matrix(rt(M * J, df = 3) / sqrt(3), nrow = M, ncol = J)
  )
  E <- std_normal_matrix(M, J, rho, block_size)

  mu_mat <- matrix(rep_len(mu, J), nrow = M, ncol = J, byrow = TRUE)
  tau_mat <- matrix(rep_len(tau, J), nrow = M, ncol = J, byrow = TRUE)
  sd_mat <- matrix(rep_len(sigma, M), nrow = M, ncol = J)

  list(delta = mu_mat + tau_mat * U + sd_mat * E, sd = sd_mat)
}


# Between-trial layer of the individual-level model (see simulate_ipd_data):
# draws the trial-specific latent effects on Y and on each marker, specified on
# the U-scale. Returns theta_Y, U_Y (length M) and delta, U_S, theta_S (M x p).
simulate_trial_parameters <- function(M, mu, tau, theta_Y_mean, theta_Y_sd,
                                      rho_delta = 0, block = rep(1, length(mu)),
                                      u_bound = 1e-3) {
  p <- length(mu)
  tau <- rep_len(tau, p)
  theta_Y <- rnorm(M, theta_Y_mean, theta_Y_sd)
  U_Y <- pnorm(theta_Y / sqrt(2))

  Z <- std_normal_matrix(M, p, rho_delta, block = block)
  delta <- matrix(mu, M, p, byrow = TRUE) + matrix(tau, M, p, byrow = TRUE) * Z
  U_S <- U_Y - delta # recycles U_Y down the rows (trials)
  n_truncated <- sum(U_S < u_bound | U_S > 1 - u_bound)
  U_S <- pmin(pmax(U_S, u_bound), 1 - u_bound)
  list(theta_Y = theta_Y, U_Y = U_Y, delta = U_Y - U_S, U_S = U_S,
       theta_S = sqrt(2) * qnorm(U_S), n_truncated = n_truncated)
}


# Simulate individual-level data from M trials with p candidate markers.
#
# Two-level hierarchical model. For trial m = 1, ..., M:
#   Between trials (specified on the U-scale):
#     theta_{Y,m} ~ N(theta_Y_mean, theta_Y_sd^2),  U_{Y,m} = Phi(theta_{Y,m} / sqrt(2))
#     delta_{m,j} = mu_j + tau_j * Z_{m,j},         Z_{m,j} ~ N(0, 1)
#     U_{j,m}     = U_{Y,m} - delta_{m,j},          theta_{j,m} = sqrt(2) Phi^{-1}(U_{j,m})
#   Within trials, for subject i with treatment A_i in {0, 1}:
#     Y_i    = theta_{Y,m} A_i + e_{Y,i}
#     S_{ij} = theta_{j,m} A_i + e_{j,i}
#   with unit-variance normal errors from the factor model
#     e_Y = F_Y,  e_j = w_Y F_Y + w_block W_{block(j)} + w_own V_j  (F_Y, W, V iid N(0, 1)),
#   w_Y = rho_YS, w_block^2 = rho_SS - rho_YS^2, w_own^2 = 1 - rho_SS, giving
#     corr(Y, S_j) = rho_YS,
#     corr(S_j, S_k) = rho_SS (same block) or rho_YS^2 (different blocks).
#
# For unit-variance normals, P(Y_1 > Y_0) = Phi(theta / sqrt(2)), so the true
# U_{Y,m}, U_{j,m} and delta_{m,j} are known exactly, and delta_{m,j} follows
# exactly the stage-2 random-effects model N(mu_j, tau_j^2). U_{j,m} is
# truncated to [u_bound, 1 - u_bound] if needed; the returned truth accounts
# for this. An optional strictly monotone `transform` (e.g. exp) is applied to
# the observed Y and S: it leaves ranks, and hence the truth, unchanged.
# Non-strictly monotone transforms (e.g. rounding) introduce ties.
#
# Arguments:
#   M          : number of trials
#   n1, n0     : treated / control sample sizes (scalar or length M)
#   mu, tau    : length-p vectors of pooled surrogacy parameters and
#                between-trial SDs (p = number of markers)
#   theta_Y_mean, theta_Y_sd : distribution of the latent effect on Y across
#                trials (theta_Y_sd > 0 is needed for trial-level surrogacy)
#   rho_YS     : within-subject correlation between Y and each marker
#   rho_SS     : within-subject correlation between markers in the same block
#                (must satisfy rho_YS^2 <= rho_SS <= 1)
#   rho_delta  : correlation of Z_{m,j} across markers in the same block
#                (between-trial correlation of the surrogacy parameters)
#   block_size : number of consecutive markers per correlated block
#   block      : optional vector of block ids (length p), overriding block_size;
#                e.g. to simulate a subset of markers with their original blocks
#   transform  : function applied elementwise to the observed Y and S
#   u_bound    : truncation bound for U_{j,m}
#
# Returns a list in the format used by SurrogateRank (y1, y0, s1, s0, study1,
# study0) plus `truth`: theta_Y and U_Y (length M), theta_S, U_S and delta
# (M x p), mu, tau, and n_truncated (number of truncated U_{j,m}).
simulate_ipd_data <- function(M, n1, n0, mu, tau,
                              theta_Y_mean = 1, theta_Y_sd = 0.3,
                              rho_YS = 0, rho_SS = 0, rho_delta = 0,
                              block_size = length(mu),
                              block = ceiling(seq_len(length(mu)) / block_size),
                              transform = identity,
                              u_bound = 1e-3) {
  p <- length(mu)
  tau <- rep_len(tau, p)
  n1 <- rep_len(n1, M)
  n0 <- rep_len(n0, M)
  if (rho_SS < rho_YS^2 || rho_SS > 1) {
    stop("Need rho_YS^2 <= rho_SS <= 1 for a valid correlation matrix.")
  }

  # ---- Between trials (U-scale) ----
  block <- match(block, unique(block)) # ids 1, ..., number of blocks
  tp <- simulate_trial_parameters(M, mu, tau, theta_Y_mean, theta_Y_sd,
                                  rho_delta, block, u_bound)
  theta_Y <- tp$theta_Y
  U_Y <- tp$U_Y
  delta <- tp$delta
  U_S <- tp$U_S
  theta_S <- tp$theta_S
  n_truncated <- tp$n_truncated

  # ---- Within trials ----
  w_Y <- rho_YS
  w_block <- sqrt(rho_SS - rho_YS^2)
  w_own <- sqrt(1 - rho_SS)

  trials <- lapply(seq_len(M), function(m) {
    n <- n1[m] + n0[m]
    A <- rep(c(1, 0), c(n1[m], n0[m]))
    F_Y <- rnorm(n)
    W <- matrix(rnorm(n * max(block)), n)[, block, drop = FALSE]
    V <- matrix(rnorm(n * p), n)
    Y <- theta_Y[m] * A + F_Y
    S <- outer(A, theta_S[m, ]) + w_Y * F_Y + w_block * W + w_own * V
    list(Y = transform(Y), S = transform(S), A = A)
  })

  bind <- function(arm, what) {
    out <- lapply(trials, function(t) {
      x <- t[[what]]
      if (is.matrix(x)) x[t$A == arm, , drop = FALSE] else x[t$A == arm]
    })
    if (what == "S") do.call(rbind, out) else unlist(out, use.names = FALSE)
  }
  marker_names <- paste0("marker", seq_len(p))
  study_names <- paste0("study", seq_len(M))

  s1 <- bind(1, "S")
  s0 <- bind(0, "S")
  colnames(s1) <- colnames(s0) <- marker_names
  dimnames(delta) <- dimnames(U_S) <- dimnames(theta_S) <- list(study_names, marker_names)
  names(U_Y) <- names(theta_Y) <- study_names

  list(
    y1 = bind(1, "Y"),
    y0 = bind(0, "Y"),
    s1 = s1,
    s0 = s0,
    study1 = rep(study_names, n1),
    study0 = rep(study_names, n0),
    truth = list(
      theta_Y = theta_Y, U_Y = U_Y,
      theta_S = theta_S, U_S = U_S, delta = delta,
      mu = mu, tau = tau, n_truncated = n_truncated
    )
  )
}


# Fit the random-effects meta-analysis (REML + HKSJ) to each marker and return
# a J x 2 matrix of TOST p-values for the CI-based (p_ci) and PI-based (p_pi)
# tests. Data are generated beforehand in the main process, so results do not
# depend on the number of cores.
# The default model is the one used by RISE-Meta (random effects, REML, HKSJ);
# `model` ("RE" or "FE") and `test` ("knha" or "z") allow other specifications.
fit_markers <- function(delta, sd, epsilon, cores = 1, model = "RE", test = "knha") {
  fit_one <- function(j) {
    r <- SurrogateRank::delta.reml.meta(
      delta = delta[, j],
      sd.delta = sd[, j],
      epsilon = epsilon,
      alternative = "two.sided",
      test = test,
      meta.analysis.method = model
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


# False discovery proportion and true positive proportion after multiplicity
# adjustment (any p.adjust method, e.g. "none", "bonferroni", "BH", "BY"),
# Gamma = {j : p*_j < alpha}.
fdp_tpp <- function(p, valid, alpha, method = "BH") {
  selected <- p.adjust(p, method = method) < alpha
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


# Mann-Whitney U-statistic P(X_1 > X_0) + 0.5 P(X_1 = X_0), via ranks.
u_stat <- function(x1, x0) {
  n1 <- as.numeric(length(x1)) # numeric to avoid integer overflow for large n
  r <- rank(c(x1, x0))
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * length(x0))
}


# Trial-level surrogacy parameter of a composite marker in each trial of
# `data` (output of simulate_ipd_data()). As in RISE-Meta, each marker is
# standardised within trial (both arms combined) and the composite is the
# weighted sum gamma = sum_j weights_j * S_j, with `weights` a named vector
# (names = marker columns). Returns delta_{gamma,m} = U_{Y,m} - U_{gamma,m},
# using the true U_{Y,m}.
composite_delta <- function(data, weights) {
  studies <- names(data$truth$U_Y)
  vapply(studies, function(st) {
    s1 <- data$s1[data$study1 == st, names(weights), drop = FALSE]
    s0 <- data$s0[data$study0 == st, names(weights), drop = FALSE]
    gamma <- scale(rbind(s1, s0)) %*% weights
    U_gamma <- u_stat(gamma[seq_len(nrow(s1))], gamma[-seq_len(nrow(s1))])
    data$truth$U_Y[[st]] - U_gamma
  }, numeric(1))
}


# Within-trial estimates of delta = U_Y - U_S and their standard errors for
# all markers at once. Vectorised version of
# SurrogateRank::delta.calculate.extension (independent samples), using the
# same Hajek-projection (placement value) variance estimator.
#   y1, y0 : primary response in treated / control
#   S1, S0 : matrices of markers (columns) in treated / control
within_trial_delta <- function(y1, y0, S1, S0) {
  n1 <- length(y1)
  n0 <- length(y0)
  # Placement values: V10_i = P(X_1i > X_0), V01_j = P(X_1 > X_0j), ties 1/2
  placements <- function(x1, x0) {
    r <- rank(c(x1, x0))
    list(V10 = (r[seq_len(n1)] - rank(x1)) / n0,
         V01 = (n1 - (r[-seq_len(n1)] - rank(x0))) / n1)
  }
  pY <- placements(y1, y0)
  pS <- lapply(seq_len(ncol(S1)), function(j) placements(S1[, j], S0[, j]))
  D10 <- pY$V10 - sapply(pS, `[[`, "V10") # n1 x p
  D01 <- pY$V01 - sapply(pS, `[[`, "V01") # n0 x p
  D10 <- matrix(D10, nrow = n1)
  D01 <- matrix(D01, nrow = n0)
  list(delta = colMeans(D10),
       sd = sqrt(apply(D10, 2, var) / n1 + apply(D01, 2, var) / n0))
}


# Fast equivalent of SurrogateRank::rise.screen.meta (independent samples,
# HKSJ random-effects meta-analysis, weight.mode = "diff.epsilon",
# normalise.weights = TRUE) for simulations: within-trial deltas, marker-wise
# meta-analysis, TOST p-values, multiplicity adjustment and composite weights
#   lambda_j = (epsilon - |mu_j|) / epsilon * sum_m 1 / (sigma^2_mj + tau^2_j),
# normalised to a maximum of 1 over the selected markers.
# Returns a data frame with one row per marker (marker, mu, tau2, p, p_pi,
# p_adjusted, selected, weight) where weight is NA for unselected markers.
# weight_all = TRUE instead computes weights for all markers (no selection),
# with the strength term truncated at 0 (a marker with |mu_j| >= epsilon gets
# weight 0), normalised to a maximum of 1 over all markers (NA if all are 0).
screen_markers <- function(data, epsilon, alpha = 0.05, test_target = c("ci", "pi"),
                           p_correction = "BH", cores = 1, weight_all = FALSE) {
  test_target <- match.arg(test_target)
  studies <- unique(data$study1)
  est <- lapply(studies, function(st) {
    i1 <- data$study1 == st
    i0 <- data$study0 == st
    within_trial_delta(data$y1[i1], data$y0[i0],
                       data$s1[i1, , drop = FALSE], data$s0[i0, , drop = FALSE])
  })
  delta <- do.call(rbind, lapply(est, `[[`, "delta")) # M x p
  sd <- do.call(rbind, lapply(est, `[[`, "sd"))

  fit_one <- function(j) {
    r <- SurrogateRank::delta.reml.meta(
      delta = delta[, j], sd.delta = sd[, j], epsilon = epsilon, alpha = alpha,
      alternative = "two.sided", test = "knha", meta.analysis.method = "RE"
    )$results
    c(mu = r$mu.delta, tau2 = r$tau2, p = r$p, p_pi = r$p.pi,
      precision = r$weights.tau.sum)
  }
  fits <- do.call(rbind, parallel::mclapply(seq_len(ncol(delta)), fit_one, mc.cores = cores))

  out <- data.frame(marker = colnames(data$s1), fits, row.names = NULL)
  p_target <- if (test_target == "pi") out$p_pi else out$p
  out$p_adjusted <- p.adjust(p_target, method = p_correction)
  out$selected <- !is.na(out$p_adjusted) & out$p_adjusted < alpha
  if (weight_all) {
    raw_weight <- pmax(epsilon - abs(out$mu), 0) / epsilon * out$precision
    out$weight <- if (max(raw_weight) > 0) raw_weight / max(raw_weight) else NA_real_
  } else {
    raw_weight <- (epsilon - abs(out$mu)) / epsilon * out$precision
    out$weight <- ifelse(out$selected, raw_weight / max(raw_weight[out$selected]), NA_real_)
  }
  out
}


# Within-subject correlation matrix of the marker errors in simulate_ipd_data:
# rho_SS within a block, rho_YS^2 between blocks, 1 on the diagonal.
marker_correlation <- function(block, rho_YS, rho_SS) {
  R <- ifelse(outer(block, block, "=="), rho_SS, rho_YS^2)
  diag(R) <- 1
  R
}


# Exact trial-level surrogacy parameter of a composite marker under the latent
# normal model of simulate_ipd_data (no transform, equal arm sizes), for new
# trials with latent effects theta_Y (length M) and theta_S (M x k).
# As in RISE-Meta, each marker is standardised within trial by its SD pooled
# over arms, sqrt(1 + theta_j^2 / 4), and gamma = sum_j weights_j * S_j / sd_j.
# Then gamma is normal within each arm, with difference in means
# sum_j c_j theta_j and variance c' R c (c_j = weights_j / sd_j), so
#   U_{gamma,m} = Phi(sum_j c_j theta_{j,m} / sqrt(2 c' R c)),
# and delta_{gamma,m} = U_{Y,m} - U_{gamma,m} with U_{Y,m} = Phi(theta_{Y,m} / sqrt(2)).
#   weights : length-k vector of composite weights
#   R       : k x k within-subject correlation matrix of the markers
composite_delta_exact <- function(theta_Y, theta_S, weights, R) {
  theta_S <- matrix(theta_S, ncol = length(weights))
  C <- sweep(1 / sqrt(1 + theta_S^2 / 4), 2, weights, "*") # c_{m,j}, M x k
  shift <- rowSums(C * theta_S)
  noise_var <- rowSums((C %*% R) * C) # c_m' R c_m for each trial
  pnorm(theta_Y / sqrt(2)) - pnorm(shift / sqrt(2 * noise_var))
}
