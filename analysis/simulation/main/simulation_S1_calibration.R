# Scenario S1: calibration (empirical FPR) under the least favourable
# configuration, mu_j = -epsilon or +epsilon with equal probability.
# Main figure: CI-based test. Supplementary figure: PI-based test.

source(fs::path("analysis", "simulation", "simulation_settings.R"))

# Settings: number of trials x sample size x between-trial SD
grid <- expand.grid(M = M_grid, nm = nm_grid, tau_rel = tau_rel_grid)

cell_fun <- function(s) {
  dat <- simulate_meta_data(
    J = J, M = s$M,
    mu = sample(c(-epsilon, epsilon), J, replace = TRUE),
    tau = s$tau_rel * epsilon,
    sigma = sigma_from_nm(s$nm)
  )
  p <- fit_markers(dat$delta, dat$sd, epsilon, cores = n_cores)
  tibble(
    alpha = alpha_grid,
    `CI-based` = rejection_rate(p[, "p_ci"], alpha_grid),
    `PI-based` = rejection_rate(p[, "p_pi"], alpha_grid)
  )
}

results <- run_grid(
  grid, cell_fun,
  file = fs::path(sim_results_folder, "S1_calibration.rds"),
  seed = sim_seed + 1
) |>
  pivot_longer(c(`CI-based`, `PI-based`), names_to = "test", values_to = "fpr")

# ---- Plots -------------------------------------------------------------------

# Panel A fixes tau / epsilon; panel B fixes M
fixed_tau_rel <- 0.5
fixed_M <- 10
tau_rel_B <- c(0, 1, 2)

calibration_panel <- function(df, colour_var, facet_var, colour_title, title) {
  lims <- c(min(alpha_grid), max(alpha_grid))
  ggplot(df, aes(alpha, pmax(fpr, lims[1] / 2), colour = {{ colour_var }})) +
    annotate("ribbon", x = lims, ymin = lims, ymax = lims[2],
             fill = "grey80", alpha = 0.5) +
    geom_abline(linetype = "dashed", colour = "grey30") +
    geom_line(linewidth = 1) +
    geom_point(size = 2) +
    scale_x_log10(breaks = alpha_grid, labels = scales::label_percent(drop0trailing = TRUE)) +
    scale_y_log10(breaks = alpha_grid, labels = scales::label_percent(drop0trailing = TRUE)) +
    coord_cartesian(xlim = lims, ylim = lims) +
    facet_grid(cols = vars({{ facet_var }}), labeller = label_parsed) +
    labs(x = "Nominal FPR", y = "Empirical FPR", colour = colour_title, title = title) +
    theme_sim() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

calibration_figure <- function(which_test) {
  df <- filter(results, test == which_test)

  pA <- df |>
    filter(tau_rel == fixed_tau_rel) |>
    mutate(M_lab = factor(label_M(M), levels = label_M(M_grid)),
           nm = factor(nm)) |>
    calibration_panel(nm, M_lab, expression(n[m]),
                      bquote("Number of trials and sample size (" * tau[j] / epsilon == .(fixed_tau_rel) * ")"))

  pB <- df |>
    filter(M == fixed_M, tau_rel %in% tau_rel_B) |>
    mutate(tau_lab = factor(paste0("tau[j] / epsilon == ", tau_rel),
                            levels = paste0("tau[j] / epsilon == ", tau_rel_B)),
           sigma_rel = factor(round(sigma_from_nm(nm) / epsilon, 2))) |>
    calibration_panel(sigma_rel, tau_lab, expression(sigma[mj] / epsilon),
                      bquote("Between- and within-trial variability (" * M == .(fixed_M) * ")"))

  pA / pB + plot_annotation(tag_levels = "A")
}

fig_main <- calibration_figure("CI-based")
fig_supp <- calibration_figure("PI-based")

ggsave(fs::path(sim_figures_folder, "Figure_S1_calibration_CI.pdf"),
       fig_main, width = 30, height = 22, units = "cm")
ggsave(fs::path(sim_figures_folder, "WebFigure_S1_calibration_PI.pdf"),
       fig_supp, width = 30, height = 22, units = "cm")
