# Scenario S6: check of the stage-1 assumption delta_hat_m ~ N(delta_m, sigma_hat_m^2)
# (approximately normal, with the estimated within-trial variance treated as
# known), using individual-level data.
# Many independent trials are simulated from the IPD generator with no
# between-trial variation (tau = 0, theta_Y_sd = 0), so every trial has the same
# true delta and each trial is an independent replicate of stage 1. In each trial
# delta_hat and its placement-value SE are computed, and the standardised
# estimates z_m = (delta_hat_m - delta_m) / sigma_hat_m should be close to N(0, 1).
# Trial sizes n_m follow nm_grid (as in S1 and S3), split equally between arms.

source(fs::path("analysis", "simulation", "simulation_settings.R"))

M_S6 <- 10000 # simulated trials per setting

delta_S6 <- epsilon # true delta (on the equivalence boundary)
ipd_args <- list(theta_Y_mean = 1, theta_Y_sd = 0, # same effect on Y in every trial
                 rho_YS = 0.5, rho_SS = 0.5)

grid <- expand.grid(n_m = nm_grid)

cell_fun <- function(s) {
  n_arm <- s$n_m / 2
  dat <- do.call(simulate_ipd_data, c(
    list(M = M_S6, n1 = n_arm, n0 = n_arm, mu = delta_S6, tau = 0),
    ipd_args
  ))
  map_dfr(seq_len(M_S6), function(m) {
    study <- paste0("study", m)
    i1 <- dat$study1 == study
    i0 <- dat$study0 == study
    est <- within_trial_delta(dat$y1[i1], dat$y0[i0],
                              dat$s1[i1, , drop = FALSE], dat$s0[i0, , drop = FALSE])
    tibble(trial = m, delta = dat$truth$delta[m, 1],
           delta_hat = est$delta, sd = est$sd)
  })
}

results <- run_grid(
  grid, cell_fun,
  file = fs::path(sim_results_folder, "S6_ipd_normality.rds"),
  seed = sim_seed + 6
)

# ---- Summary table -----------------------------------------------------------

# z is not finite if the estimated SD is 0 (possible in very small trials)
results <- results |> mutate(z = (delta_hat - delta) / sd)

summary_S6 <- results |>
  group_by(n_m) |>
  summarise(
    n_sd_zero = sum(!is.finite(z)),
    mean_z = mean(z[is.finite(z)]),
    sd_z = sd(z[is.finite(z)]),
    coverage = mean(abs(z) <= qnorm(0.975)), # 95% Wald CI (SD 0 counts as miss)
    .groups = "drop"
  )
summary_S6

# ---- Plot --------------------------------------------------------------------

n_labs <- function(x) paste0("n[m] == ", x)

plot_data <- results |>
  filter(is.finite(z)) |>
  mutate(n_lab = factor(n_labs(n_m), levels = n_labs(sort(unique(n_m)))))

cov_labels <- summary_S6 |>
  mutate(n_lab = factor(n_labs(n_m), levels = levels(plot_data$n_lab)),
         label = sprintf("95%% CI coverage: %.1f%%", 100 * coverage))

fig <- ggplot(plot_data, aes(z)) +
  geom_histogram(aes(y = after_stat(density)), binwidth = 0.25,
                 fill = "grey80", colour = "white") +
  stat_function(fun = dnorm, colour = "#4D74B8", linewidth = 0.8) +
  geom_text(data = cov_labels, aes(x = -Inf, y = Inf, label = label),
            hjust = -0.05, vjust = 1.5, size = 3.5) +
  facet_grid(cols = vars(n_lab), labeller = label_parsed) +
  coord_cartesian(xlim = c(-4, 4)) +
  labs(x = expression((hat(delta)[m] - delta[m]) / hat(sigma)[m]), y = "Density") +
  theme_sim()

fig

ggsave(fs::path(sim_figures_folder, "WebFigure_S6_ipd_normality.pdf"),
       fig, width = 24, height = 9, units = "cm")
