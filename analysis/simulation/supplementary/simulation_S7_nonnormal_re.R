# Scenario S7: robustness of the calibration to non-normal random effects.
# As S1 (least favourable configuration, mu_j = -epsilon or +epsilon with equal
# probability), but the trial-level deviations delta_{m,j} - mu_j follow a
# normal, right-skewed (centred exponential) or heavy-tailed (t_3)
# distribution, each standardised to SD tau_j. The test targets mu_j, so the
# null hypothesis is unchanged; only the normality assumption of stage 2 is
# violated. Low within-trial noise, so that the random-effects distribution
# dominates the variability of delta_hat, increasingly so as tau_j grows.
# Only the CI-based test is shown: the PI-based test is more conservative, so
# FPR control for the CI-based test implies it for the PI-based test.
# With right skew, the two boundaries are not symmetric: the FPR is also
# reported separately for mu_j = -epsilon and mu_j = +epsilon (summary table).

source(fs::path("analysis", "simulation", "simulation_settings.R"))

J_S7 <- 20000 # markers per cell (MC SE of the FPR at alpha = 0.05: 0.0015)
nm_S7 <- 250
tau_rel_S7 <- c(0.5, 1, 2)
re_dists <- c(Normal = "normal", Skewed = "skewed", `Heavy-tailed` = "heavy")

grid <- expand.grid(M = M_grid, tau_rel = tau_rel_S7, re_dist = unname(re_dists),
                    stringsAsFactors = FALSE)

cell_fun <- function(s) {
  mu <- sample(c(-epsilon, epsilon), J_S7, replace = TRUE)
  dat <- simulate_meta_data(
    J = J_S7, M = s$M,
    mu = mu,
    tau = s$tau_rel * epsilon,
    sigma = sigma_from_nm(nm_S7),
    re_dist = s$re_dist
  )
  p <- fit_markers(dat$delta, dat$sd, epsilon, cores = n_cores)
  tibble(
    fpr = rejection_rate(p[, "p_ci"], alpha),
    fpr_lower = rejection_rate(p[mu < 0, "p_ci"], alpha), # mu_j = -epsilon
    fpr_upper = rejection_rate(p[mu > 0, "p_ci"], alpha)  # mu_j = +epsilon
  )
}

results <- run_grid(
  grid, cell_fun,
  file = fs::path(sim_results_folder, "S7_nonnormal_re.rds"),
  seed = sim_seed + 7
) |>
  mutate(re_dist = factor(re_dist, levels = re_dists, labels = names(re_dists)),
         tau_lab = factor(paste0("tau[j] / epsilon == ", tau_rel),
                          levels = paste0("tau[j] / epsilon == ", tau_rel_S7)))

# ---- Summary table -----------------------------------------------------------

summary_S7 <- results |> arrange(tau_rel, re_dist, M)
summary_S7

# ---- Plot --------------------------------------------------------------------

dist_cols <- c(Normal = "grey50", Skewed = "#E08A00", `Heavy-tailed` = "#2A9D8F")

fig <- ggplot(results, aes(factor(M), fpr, colour = re_dist, group = re_dist)) +
  geom_hline(yintercept = alpha, linetype = "dashed", colour = "grey30") +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  facet_grid(cols = vars(tau_lab), labeller = label_parsed) +
  scale_colour_manual(values = dist_cols) +
  scale_y_continuous(labels = scales::label_percent()) +
  expand_limits(y = 0) +
  labs(x = "Number of trials M", y = "Empirical FPR, CI-based test (nominal 5%)",
       colour = "Random effects") +
  theme_sim()

fig

ggsave(fs::path(sim_figures_folder, "WebFigure_S7_nonnormal_re.pdf"),
       fig, width = 26, height = 10, units = "cm")
