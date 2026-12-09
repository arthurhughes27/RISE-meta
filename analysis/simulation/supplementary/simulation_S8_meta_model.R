# Scenario S8: calibration under alternative meta-analysis models.
# As S1 (least favourable configuration, mu_j = -epsilon or +epsilon with equal
# probability), comparing the empirical FPR of the CI-based test at the nominal
# level for three specifications of the stage-2 model:
#   - fixed effects (FE, tau_j^2 = 0 assumed, z-test)
#   - random effects with the conventional variance (REML, z-test)
#   - random effects with the HKSJ variance (REML, t-test; used by RISE-Meta)
# The FE model ignores between-trial heterogeneity, and the conventional RE
# variance ignores the uncertainty in tau_j^2, so both are expected to be
# anti-conservative when tau_j > 0, increasingly so for few trials.
# (Replaces the archived simulation_parametric_calibration_metaAnalysisModel.R.)

source(fs::path("analysis", "simulation", "simulation_settings.R"))

J_S8 <- 20000 # markers per cell (MC SE of the FPR at alpha = 0.05: 0.0015)
nm_S8 <- 50 # sigma = epsilon
models <- tribble(
  ~model, ~test,  ~label,
  "FE",   "z",    "FE",
  "RE",   "z",    "RE (conventional)",
  "RE",   "knha", "RE (HKSJ)"
)

grid <- expand.grid(M = M_grid, tau_rel = tau_rel_grid, model_id = seq_len(nrow(models)))

cell_fun <- function(s) {
  spec <- models[s$model_id, ]
  dat <- simulate_meta_data(
    J = J_S8, M = s$M,
    mu = sample(c(-epsilon, epsilon), J_S8, replace = TRUE),
    tau = s$tau_rel * epsilon,
    sigma = sigma_from_nm(nm_S8)
  )
  p <- fit_markers(dat$delta, dat$sd, epsilon, cores = n_cores,
                   model = spec$model, test = spec$test)
  tibble(fpr = rejection_rate(p[, "p_ci"], alpha))
}

results <- run_grid(
  grid, cell_fun,
  file = fs::path(sim_results_folder, "S8_meta_model.rds"),
  seed = sim_seed + 8
) |>
  mutate(model = factor(models$label[model_id], levels = models$label),
         M_lab = factor(label_M(M), levels = label_M(M_grid)))

# ---- Summary table -----------------------------------------------------------

summary_S8 <- results |>
  select(model, M, tau_rel, fpr) |>
  pivot_wider(names_from = model, values_from = fpr) |>
  arrange(M, tau_rel)
summary_S8

# ---- Plot --------------------------------------------------------------------

model_cols <- c(FE = "#BD0087", `RE (conventional)` = "#E08A00", `RE (HKSJ)` = "#4D74B8")

fig <- ggplot(results, aes(tau_rel, fpr, colour = model)) +
  geom_hline(yintercept = alpha, linetype = "dashed", colour = "grey30") +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  facet_grid(cols = vars(M_lab), labeller = label_parsed) +
  scale_colour_manual(values = model_cols) +
  scale_y_continuous(labels = scales::label_percent()) +
  expand_limits(y = 0) +
  labs(x = expression(tau[j] / epsilon), y = "Empirical FPR, CI-based test (nominal 5%)",
       colour = "Meta-analysis model") +
  theme_sim()

fig

ggsave(fs::path(sim_figures_folder, "WebFigure_S8_meta_model.pdf"),
       fig, width = 26, height = 10, units = "cm")
