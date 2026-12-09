# Scenario S9: rejection rate of the CI-based test as a function of the pooled
# surrogacy parameter mu_j. For |mu_j| < epsilon (valid surrogates) this is the
# power, and for |mu_j| >= epsilon (invalid surrogates) the FPR, which is
# largest at the boundary |mu_j| = epsilon (the least favourable configuration
# used in S1) and decreases further away from it. The model is symmetric in
# mu_j, so only mu_j >= 0 is shown.
# (Replaces the archived simulation_parametric_calibration_trueMean.R and
# simulation_parametric_power_trueMean.R.)

source(fs::path("analysis", "simulation", "simulation_settings.R"))

J_S9 <- 10000 # markers per cell (MC SE of a rejection rate <= 0.005)
nm_S9 <- 50 # sigma = epsilon
mu_rel_S9 <- seq(0, 2, by = 0.1) # mu_j / epsilon
tau_rel_S9 <- c(0, 0.5, 1)

grid <- expand.grid(M = M_grid, tau_rel = tau_rel_S9, mu_rel = mu_rel_S9)

cell_fun <- function(s) {
  dat <- simulate_meta_data(
    J = J_S9, M = s$M,
    mu = s$mu_rel * epsilon,
    tau = s$tau_rel * epsilon,
    sigma = sigma_from_nm(nm_S9)
  )
  p <- fit_markers(dat$delta, dat$sd, epsilon, cores = n_cores)
  tibble(rejection = rejection_rate(p[, "p_ci"], alpha))
}

results <- run_grid(
  grid, cell_fun,
  file = fs::path(sim_results_folder, "S9_rejection_vs_mu.rds"),
  seed = sim_seed + 9
) |>
  mutate(M = factor(M, levels = M_grid),
         tau_lab = factor(paste0("tau[j] / epsilon == ", tau_rel),
                          levels = paste0("tau[j] / epsilon == ", tau_rel_S9)))

# ---- Plot --------------------------------------------------------------------

M_cols <- c("#9DB7E3", "#4D74B8", "#1B3A6B")
names(M_cols) <- M_grid

fig <- ggplot(results, aes(mu_rel, rejection, colour = M)) +
  annotate("rect", xmin = -Inf, xmax = 1, ymin = -Inf, ymax = Inf,
           fill = "grey90") +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey30") +
  geom_hline(yintercept = alpha, linetype = "dashed", colour = "grey30") +
  geom_line(linewidth = 1) +
  geom_point(size = 1.5) +
  facet_grid(cols = vars(tau_lab), labeller = label_parsed) +
  scale_colour_manual(values = M_cols) +
  scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1)) +
  labs(x = expression(mu[j] / epsilon ~ "(shaded: valid surrogates)"),
       y = "Rejection rate, CI-based test", colour = "Number of trials M") +
  theme_sim()

fig

ggsave(fs::path(sim_figures_folder, "WebFigure_S9_rejection_vs_mu.pdf"),
       fig, width = 26, height = 10, units = "cm")
