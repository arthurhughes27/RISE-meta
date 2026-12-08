# Scenario S3: CI- vs PI-based test under between-trial heterogeneity.
# Selection rate as a function of the between-trial SD tau_j, for markers with
# normal random effects and mu_j = 0 (valid on average, but increasingly
# inconsistent across trials as tau_j grows).

source(fs::path("analysis", "simulation", "simulation_settings.R"))

J_S3 <- 10000 # selection rates only, so fewer markers suffice (MC SE <= 0.005)
nm_S3 <- 250 # low within-trial noise to isolate between-trial heterogeneity
mu_S3 <- 0
tau_rel_S3 <- seq(0, 1.5, by = 0.1)

grid <- expand.grid(M = M_grid, tau_rel = tau_rel_S3)

cell_fun <- function(s) {
  dat <- simulate_meta_data(
    J = J_S3, M = s$M,
    mu = mu_S3,
    tau = s$tau_rel * epsilon,
    sigma = sigma_from_nm(nm_S3)
  )
  p <- fit_markers(dat$delta, dat$sd, epsilon, cores = n_cores)
  tibble(
    `CI-based` = rejection_rate(p[, "p_ci"], alpha),
    `PI-based` = rejection_rate(p[, "p_pi"], alpha)
  )
}

results <- run_grid(
  grid, cell_fun,
  file = fs::path(sim_results_folder, "S3_heterogeneity.rds"),
  seed = sim_seed + 3
) |>
  pivot_longer(c(`CI-based`, `PI-based`), names_to = "test", values_to = "selection")

# ---- Plot --------------------------------------------------------------------

fig <- results |>
  mutate(M_lab = factor(label_M(M), levels = label_M(M_grid))) |>
  ggplot(aes(tau_rel, selection, colour = test)) +
  geom_line(linewidth = 1) +
  geom_point(size = 1.5) +
  facet_grid(cols = vars(M_lab), labeller = label_parsed) +
  scale_colour_manual(values = test_cols) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = expression("Between-trial SD " * tau[j] / epsilon),
       y = "Selection rate", colour = "Test") +
  theme_sim()

fig

ggsave(fs::path(sim_figures_folder, "Figure_S3_heterogeneity.pdf"),
       fig, width = 30, height = 11, units = "cm")
