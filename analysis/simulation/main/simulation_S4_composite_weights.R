# Scenario S4: impact of the composite weights, for a fixed set of valid
# surrogates (no selection step, so that the number of training trials only
# affects how well the weights are estimated, not which markers are combined).
# Each replicate:
#   1. Simulate individual-level training data from M_train trials for K valid
#      markers, in two quality classes:
#        - strong: mu_j close to 0, no between-trial heterogeneity
#        - weak:   mu_j further from 0 (but within the margin), heterogeneous
#      Biases are one-sided (mu_j >= 0, i.e. U_S < U_Y: markers capture part of
#      the effect on Y), and trial-level deviations are correlated across
#      markers (rho_delta), so that neither cancels when markers are summed.
#   2. Estimate mu_j, tau_j^2 and the within-trial variances by RISE-Meta
#      (stages 1 and 2) and compute the proposed weights lambda_j
#      (strength x precision) for all K markers.
#   3. Combine all K markers with (i) the proposed weights and (ii) equal
#      weights, and compute the exact surrogacy parameter delta_{gamma,m} of
#      the composite in a large number of new trials from the same population
#      (no simulated patients needed under the latent normal model, see
#      composite_delta_exact()).
# Metrics per scheme: MSE = mean_m delta_{gamma,m}^2 = mu_gamma^2 + tau_gamma^2
# (expected squared error when the composite's effect stands in for the effect
# on Y in a new trial), with its components mu_gamma and tau_gamma.
# Equal weights do not depend on the training data, so their error does not
# change with M_train (apart from the marker draws); the proposed weights
# should improve as M_train grows.

source(fs::path("analysis", "simulation", "simulation_settings.R"))

n_rep_S4 <- 200 # replicates per setting
K_S4 <- 20 # number of (valid) markers in the composite

n_train <- 50 # subjects per arm in each training trial
n_new_trials <- 10000 # new trials for the exact evaluation (cheap)
prop_strong <- 0.5 # proportion of strong markers

# Marker classes (mu_j in units of epsilon; tau_j in units of epsilon)
mu_strong <- c(0, 0.1) # mu_j ~ U(0, 0.1 epsilon)
tau_strong <- 0
mu_weak <- c(0.25, 0.75) # mu_j ~ U(0.25 epsilon, 0.75 epsilon)
tau_weak <- 0.5

# Correlations: all markers form one block; high within-subject correlation
# (rho_SS) keeps the inflation of the composite's effect small, and
# rho_delta correlates the trial-level deviations of the markers.
ipd_args <- list(theta_Y_mean = 1, theta_Y_sd = 0.3, # effect on Y across trials
                 rho_YS = 0.3, rho_SS = 0.5, rho_delta = 0.5)
block_S4 <- rep(1, K_S4)

grid <- expand.grid(M_train = c(3, 10, 25))

one_replicate <- function(M_train) {
  # Marker population: strong markers first, then weak
  J_strong <- round(prop_strong * K_S4)
  strong <- seq_len(K_S4) <= J_strong
  mu <- epsilon * ifelse(strong,
                         runif(K_S4, mu_strong[1], mu_strong[2]),
                         runif(K_S4, mu_weak[1], mu_weak[2]))
  tau <- epsilon * ifelse(strong, tau_strong, tau_weak)

  # 1. Training data
  train <- do.call(simulate_ipd_data, c(
    list(M = M_train, n1 = n_train, n0 = n_train, mu = mu, tau = tau, block = block_S4),
    ipd_args
  ))

  # 2. Estimation (stages 1 and 2) and weights for all K markers (no
  #    selection). screen_markers() gives the same estimates as
  #    SurrogateRank::rise.screen.meta but is about 50 times faster.
  screen <- screen_markers(train, epsilon, alpha, cores = n_cores, weight_all = TRUE)
  weights <- list(
    Proposed = screen$weight,
    Equal = rep(1, K_S4)
  )

  # 3. Exact evaluation in new trials from the same population
  new <- simulate_trial_parameters(
    M = n_new_trials, mu = mu, tau = tau,
    theta_Y_mean = ipd_args$theta_Y_mean, theta_Y_sd = ipd_args$theta_Y_sd,
    rho_delta = ipd_args$rho_delta, block = block_S4
  )
  R <- marker_correlation(block_S4, ipd_args$rho_YS, ipd_args$rho_SS)

  map_dfr(names(weights), function(scheme) {
    w <- weights[[scheme]]
    if (anyNA(w)) { # all proposed weights 0 (all |mu_j_hat| >= epsilon): very rare
      return(tibble(scheme = scheme, weight_strong = NA_real_,
                    mse = NA_real_, mu_gamma = NA_real_, tau_gamma = NA_real_))
    }
    d <- composite_delta_exact(new$theta_Y, new$theta_S, w, R)
    tibble(scheme = scheme, weight_strong = sum(w[strong]) / sum(w),
           mse = mean(d^2), mu_gamma = mean(d), tau_gamma = sd(d))
  })
}

cell_fun <- function(s) {
  map_dfr(seq_len(n_rep_S4), function(r) {
    one_replicate(s$M_train) |> mutate(rep = r, .before = 1)
  })
}

results <- run_grid(
  grid, cell_fun,
  file = fs::path(sim_results_folder, "S4_composite_weights.rds"),
  seed = sim_seed + 4
)

# ---- Summary table -----------------------------------------------------------

summary_S4 <- results |>
  group_by(M_train, scheme) |>
  summarise(
    n_failed = sum(is.na(mse)),
    across(c(weight_strong, mse, mu_gamma, tau_gamma), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  )
summary_S4

# ---- Plots -------------------------------------------------------------------

scheme_cols <- c(Equal = "grey70", Proposed = "#4D74B8")

plot_data <- results |>
  filter(!is.na(mse)) |>
  mutate(scheme = factor(scheme, levels = c("Equal", "Proposed")),
         M_lab = factor(label_M(M_train), levels = label_M(sort(unique(M_train)))))

scheme_boxplot <- function(df, y) {
  ggplot(df, aes(scheme, {{ y }}, fill = scheme)) +
    geom_boxplot(outlier.size = 0.8) +
    scale_fill_manual(values = scheme_cols, guide = "none") +
    labs(x = "Composite weights") +
    theme_sim()
}

# Figure 1: root MSE of the composite surrogacy parameter in new trials,
# relative to epsilon (typical error as a fraction of the equivalence margin)
fig_rmse <- plot_data |>
  mutate(rmse_rel = sqrt(mse) / epsilon) |>
  scheme_boxplot(rmse_rel) +
  facet_grid(cols = vars(M_lab), labeller = label_parsed) +
  expand_limits(y = 0) +
  labs(y = expression(sqrt(MSE) / epsilon ~ "of" ~ delta[gamma] ~ "in new trials"))

fig_rmse

ggsave(fs::path(sim_figures_folder, "Figure_S4_composite_weights_rmse.pdf"),
       fig_rmse, width = 20, height = 10, units = "cm")

# Figure 2: mean of the composite surrogacy parameter across new trials
fig_mu <- scheme_boxplot(plot_data, mu_gamma) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  facet_grid(cols = vars(M_lab), labeller = label_parsed) +
  labs(y = expression("Mean " * mu[gamma] * " of " * delta[gamma] * " in new trials"))

fig_mu

ggsave(fs::path(sim_figures_folder, "WebFigure_S4_composite_weights_mu.pdf"),
       fig_mu, width = 20, height = 10, units = "cm")

# Figure 3: SD of the composite surrogacy parameter across new trials
fig_tau <- scheme_boxplot(plot_data, tau_gamma) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  facet_grid(cols = vars(M_lab), labeller = label_parsed) +
  labs(y = expression("SD " * tau[gamma] * " of " * delta[gamma] * " in new trials"))

fig_tau

ggsave(fs::path(sim_figures_folder, "WebFigure_S4_composite_weights_tau.pdf"),
       fig_tau, width = 20, height = 10, units = "cm")
