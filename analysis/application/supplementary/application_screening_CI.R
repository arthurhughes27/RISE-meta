# Supplementary analysis: RISE-Meta screening as in the main analysis
# (application_screening.R), but with the confidence-interval-based equivalence
# test (95% CI of the pooled mu_j within +/- epsilon), BH correction at 5%.

source(fs::path("analysis", "application", "application_setup.R"))

screen_file <- fs::path(app_results_folder, paste0("screening_CI_day", app_tp, ".rds"))
if (file.exists(screen_file)) {
  screen_ci <- readRDS(screen_file)
} else {
  screen_ci <- run_screen(app_inputs, test_target = "ci")
  saveRDS(screen_ci, screen_file)
}

meta_ci <- screen_ci$screening.metrics.meta %>% arrange(p.unadjusted)

message(sprintf("%d modules selected (CI-based test, BH %.0f%%)",
                sum(meta_ci$p.adjusted < app_alpha, na.rm = TRUE), 100 * app_alpha))
meta_ci %>%
  select(marker, n.studies, mu.delta, ci.delta.lower, ci.delta.upper,
         pi.delta.lower, pi.delta.upper, tau2, p.unadjusted, p.adjusted) %>%
  print(n = 20, width = Inf)

write_csv(meta_ci, fs::path(app_results_folder, paste0("screening_CI_day", app_tp, ".csv")))

# Screening plot of the top 20 modules, as returned by rise.screen.meta
fig_screen_ci <- screen_ci$gamma.s.plot$screen.plot
fig_screen_ci
save_app_figure("WebFigure_application_screening_CI.pdf", fig_screen_ci, width = 40, height = 23)
