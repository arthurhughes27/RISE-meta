# Scenario S2: power for valid surrogates, mu_j ~ U(-epsilon, epsilon).
# Main figure: CI-based test. Supplementary figure: PI-based test.

source(fs::path("analysis", "simulation", "simulation_settings.R"))

tau_rel_power <- c(0, 0.25, 0.5, 1, 2)

# Settings: number of trials x sample size x between-trial SD
grid <- expand.grid(M = M_grid, nm = nm_grid, tau_rel = tau_rel_power)

cell_fun <- function(s) {
  dat <- simulate_meta_data(
    J = J, M = s$M,
    mu = runif(J, -epsilon, epsilon),
    tau = s$tau_rel * epsilon,
    sigma = sigma_from_nm(s$nm)
  )
  p <- fit_markers(dat$delta, dat$sd, epsilon, cores = n_cores)
  tibble(
    `CI-based` = rejection_rate(p[, "p_ci"], alpha),
    `PI-based` = rejection_rate(p[, "p_pi"], alpha)
  )
}

results <- run_grid(
  grid, cell_fun,
  file = fs::path(sim_results_folder, "S2_power.rds"),
  seed = sim_seed + 2
) |>
  pivot_longer(c(`CI-based`, `PI-based`), names_to = "test", values_to = "power")

# ---- Plots -------------------------------------------------------------------

power_figure <- function(which_test) {
  results |>
    filter(test == which_test) |>
    mutate(M_lab = factor(label_M(M), levels = label_M(M_grid)),
           sigma_rel = factor(round(sigma_from_nm(nm) / epsilon, 2))) |>
    ggplot(aes(tau_rel, power, colour = sigma_rel)) +
    geom_line(linewidth = 1) +
    geom_point(size = 2) +
    facet_grid(cols = vars(M_lab), labeller = label_parsed) +
    scale_x_continuous(breaks = tau_rel_power) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = expression(tau[j] / epsilon), y = "Empirical power",
         colour = expression(sigma[mj] / epsilon)) +
    theme_sim()
}

ggsave(fs::path(sim_figures_folder, "Figure_S2_power_CI.pdf"),
       power_figure("CI-based"), width = 30, height = 11, units = "cm")
ggsave(fs::path(sim_figures_folder, "WebFigure_S2_power_PI.pdf"),
       power_figure("PI-based"), width = 30, height = 11, units = "cm")
