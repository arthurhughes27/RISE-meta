# Scenario S4: multiple testing with a mix of valid and invalid markers.
# Each replicate is one high-dimensional dataset of J_S4 markers, a proportion
# pi_valid of which are valid (mu_j ~ U(-epsilon, epsilon)); the rest are
# invalid at the null boundary (mu_j = +/- epsilon). Markers are either
# independent or equicorrelated (rho) within blocks, in both the random
# effects and the within-trial estimation errors. P-values are adjusted with
# Benjamini-Hochberg; we report FDR (mean FDP) and power (mean TPP).

source(fs::path("analysis", "simulation", "simulation_settings.R"))

J_S4 <- 1000 # markers per dataset
n_rep <- 200 # datasets per setting
block_size <- 50 # size of correlated marker blocks
nm_S4 <- 250 # low within-trial noise so that power after BH is not trivially 0
tau_rel_S4 <- 0.25

grid <- expand.grid(M = M_grid, pi_valid = c(0.01, 0.1, 0.5), rho = c(0, 0.5))

cell_fun <- function(s) {
  J_valid <- round(s$pi_valid * J_S4)
  valid <- seq_len(J_S4) <= J_valid
  reps <- lapply(seq_len(n_rep), function(r) {
    mu <- c(runif(J_valid, -epsilon, epsilon),
            sample(c(-epsilon, epsilon), J_S4 - J_valid, replace = TRUE))
    dat <- simulate_meta_data(
      J = J_S4, M = s$M, mu = mu,
      tau = tau_rel_S4 * epsilon,
      sigma = sigma_from_nm(nm_S4),
      rho = s$rho, block_size = block_size
    )
    p <- fit_markers(dat$delta, dat$sd, epsilon, cores = n_cores)
    rbind(`CI-based` = bh_fdp_tpp(p[, "p_ci"], valid, alpha),
          `PI-based` = bh_fdp_tpp(p[, "p_pi"], valid, alpha))
  })
  arr <- simplify2array(reps) # test x metric x replicate
  tibble(
    test = rownames(arr),
    fdr = rowMeans(arr[, "fdp", ]),
    fdr_se = apply(arr[, "fdp", ], 1, sd) / sqrt(n_rep),
    power = rowMeans(arr[, "tpp", ]),
    power_se = apply(arr[, "tpp", ], 1, sd) / sqrt(n_rep)
  )
}

results <- run_grid(
  grid, cell_fun,
  file = fs::path(sim_results_folder, "S4_multiple_testing.rds"),
  seed = sim_seed + 4
)

# ---- Plot --------------------------------------------------------------------

fig

fig <- results |>
  pivot_longer(c(fdr, power), names_to = "metric", values_to = "value") |>
  mutate(M_lab = factor(label_M(M), levels = label_M(M_grid)),
         metric = factor(metric, levels = c("fdr", "power"), labels = c("FDR", "Power")),
         rho = factor(rho),
         pi_valid = factor(pi_valid)) |>
  ggplot(aes(pi_valid, value, colour = test, linetype = rho,
             group = interaction(test, rho))) +
  geom_hline(data = tibble(metric = factor("FDR", levels = c("FDR", "Power")), y = alpha),
             aes(yintercept = y), linetype = "dotted", colour = "grey30") +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  facet_grid(rows = vars(metric), cols = vars(M_lab), scales = "free_y",
             labeller = labeller(M_lab = label_parsed, metric = label_value)) +
  scale_colour_manual(values = test_cols) +
  labs(x = "Proportion of valid markers", y = NULL,
       colour = "Test", linetype = expression(rho)) +
  theme_sim()

ggsave(fs::path(sim_figures_folder, "Figure_S4_multiple_testing.pdf"),
       fig, width = 30, height = 18, units = "cm")
