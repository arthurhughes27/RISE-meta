# Master application script: runs all application scripts (day-7 influenza
# application; settings in application_settings.R, shared setup in application_setup.R).
# Results are cached in output/results/application/ (delete a file to re-run).
# Previous application scripts are kept in analysis/application/archive/.

scripts <- c(
  # Main text
  "main/application_screening.R",              # PI-based screening of the BTMs
  "main/application_crossfit_LOTO.R",          # leave-one-trial-out composite (top K modules)
  # Supplementary material
  "supplementary/application_screening_CI.R"   # CI-based screening
)

for (s in scripts) {
  message("Running ", s)
  local(source(fs::path("analysis", "application", s), local = TRUE))
}
