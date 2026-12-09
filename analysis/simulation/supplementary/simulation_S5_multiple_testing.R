# Scenario S5: multiplicity correction with a mix of valid and invalid markers.
# Each replicate is one high-dimensional dataset of J_S5 independent markers, a
# proportion pi_valid of which are valid with a common strength |mu_j| = mu_valid
# (random sign); the rest are invalid at the null boundary (mu_j = +/- epsilon,
# the worst case for false discoveries). CI-based p-values are left unadjusted
# or adjusted with Bonferroni, Benjamini-Hochberg (BH) or Benjamini-Yekutieli
# (BY), and we report power (mean TPP) and FDR (mean FDP) as a function of the
# strength of the valid markers, mu_valid / epsilon (0 = perfect surrogate on
# average, 1 = on the boundary).

source(fs::path("analysis", "simulation", "simulation_settings.R"))

J_S5 <- 1000 # markers per dataset
n_rep <- 200 # datasets per setting
M_S5 <- 10
sigma_rel_S5 <- 0.5
tau_rel_S5 <- 0.25
pi_valid_S5 <- 0.1
corrections <- c(Unadjusted = "none", Bonferroni = "bonferroni", BH = "BH", BY = "BY")

grid <- expand.grid(mu_valid_rel = seq(0, 0.9, by = 0.1))

cell_fun <- function(s) {
  J_valid <- round(pi_valid_S5 * J_S5)
  valid <- seq_len(J_S5) <= J_valid
  reps <- lapply(seq_len(n_rep), function(r) {
    mu <- epsilon * c(s$mu_valid_rel * sample(c(-1, 1), J_valid, replace = TRUE),
                      sample(c(-1, 1), J_S5 - J_valid, replace = TRUE))
    dat <- simulate_meta_data(
      J = J_S5, M = M_S5, mu = mu,
      tau = tau_rel_S5 * epsilon,
      sigma = sigma_rel_S5 * epsilon
    )
    p <- fit_markers(dat$delta, dat$sd, epsilon, cores = n_cores)[, "p_ci"]
    t(sapply(corrections, function(m) fdp_tpp(p, valid, alpha, method = m)))
  })
  arr <- simplify2array(reps) # correction x metric x replicate
  tibble(
    correction = names(corrections),
    fdr = rowMeans(arr[, "fdp", ]),
    fdr_se = apply(arr[, "fdp", ], 1, sd) / sqrt(n_rep),
    power = rowMeans(arr[, "tpp", ]),
    power_se = apply(arr[, "tpp", ], 1, sd) / sqrt(n_rep)
  )
}

results <- run_grid(
  grid, cell_fun,
  file = fs::path(sim_results_folder, "S5_multiple_testing.rds"),
  seed = sim_seed + 5
)

# ---- Summary table -----------------------------------------------------------

summary_S5 <- results |> arrange(correction, mu_valid_rel)
summary_S5

# ---- Plot --------------------------------------------------------------------

corr_cols <- c(Unadjusted = "#E41A1C", Bonferroni = "#377EB8", BH = "#4DAF4A", BY = "#984EA3")
corr_lty <- c(Unadjusted = "solid", Bonferroni = "dashed", BH = "dotted", BY = "dotdash")

plot_data <- results |>
  pivot_longer(c(fdr, power), names_to = "metric", values_to = "value") |>
  mutate(metric = factor(metric, levels = c("power", "fdr"),
                         labels = c("Empirical power", "False discovery rate")),
         correction = factor(correction, levels = names(corrections)))

fig <- ggplot(plot_data, aes(mu_valid_rel, value, colour = correction, linetype = correction)) +
  geom_hline(data = tibble(metric = factor("False discovery rate", levels = levels(plot_data$metric)),
                           y = alpha),
             aes(yintercept = y), linetype = "dashed", colour = "grey30") +
  geom_line(linewidth = 1) +
  facet_grid(cols = vars(metric)) +
  scale_colour_manual(values = corr_cols) +
  scale_linetype_manual(values = corr_lty) +
  scale_x_continuous(breaks = seq(0, 0.9, by = 0.3)) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = expression("Strength of valid markers, " * group("|", mu[j], "|") / epsilon),
       y = NULL, colour = "Correction", linetype = "Correction") +
  theme_sim()

fig

ggsave(fs::path(sim_figures_folder, "WebFigure_S5_multiple_testing.pdf"),
       fig, width = 26, height = 11, units = "cm")
