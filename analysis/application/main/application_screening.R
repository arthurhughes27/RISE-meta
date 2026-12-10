# Main analysis: RISE-Meta screening (stages 1 and 2) of the Blood Transcriptional
# Modules as surrogates of the antibody response to inactivated influenza vaccine,
# with gene expression at day 7 against day 0. Each study is one trial.
# Modules are selected with the prediction-interval-based equivalence test
# (95% PI of delta_new within +/- epsilon, epsilon = 0.2 fixed in advance) and
# BH correction across modules at 5%. No composite is built in the main analysis.

source(fs::path("analysis", "application", "application_setup.R"))

screen_file <- fs::path(app_results_folder, paste0("screening_PI_day", app_tp, ".rds"))
if (file.exists(screen_file)) {
  screen_pi <- readRDS(screen_file)
} else {
  screen_pi <- run_screen(app_inputs, test_target = "pi")
  saveRDS(screen_pi, screen_file)
}

meta_pi <- screen_pi$screening.metrics.meta %>% arrange(p.unadjusted)

# ---- Results --------------------------------------------------------------------

message(sprintf("%d trials, %d participants, %d modules; %d selected (PI-based test, BH %.0f%%)",
                length(app_studies), length(app_inputs$yone), nrow(meta_pi),
                sum(meta_pi$p.adjusted < app_alpha, na.rm = TRUE), 100 * app_alpha))

# Modules for which some trials were dropped from the meta-analysis because the
# within-trial SE of delta_hat was exactly 0 (complete concordance with Y)
meta_pi %>% filter(n.studies < length(app_studies)) %>% count(n.studies)

meta_pi %>%
  select(marker, n.studies, mu.delta, ci.delta.lower, ci.delta.upper,
         pi.delta.lower, pi.delta.upper, tau2, I2, p.unadjusted, p.adjusted) %>%
  print(n = 20, width = Inf)

write_csv(meta_pi, fs::path(app_results_folder, paste0("screening_PI_day", app_tp, ".csv")))

# ---- Figure ---------------------------------------------------------------------

# Screening plot of the top 20 modules, as returned by rise.screen.meta
fig_screen <- screen_pi$gamma.s.plot$screen.plot
fig_screen
save_app_figure("Figure_application_screening_PI.pdf", fig_screen, width = 40, height = 23)
