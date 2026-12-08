# Master simulation script: runs all scenarios of the parametric simulation study.
# Each script caches its results in output/results/simulation/ and is skipped
# if the cached file exists (delete it to re-run). Shared settings are in
# simulation_settings.R and helper functions in R/simulation_functions.R.
# Previous simulation scripts are kept in analysis/simulation/archive/.

scripts <- c(
  "simulation_S1_calibration.R",      # calibration (FPR) under the LFC
  "simulation_S2_power.R",            # power for valid markers
  "simulation_S3_heterogeneity.R",    # CI- vs PI-based test under heterogeneity
  "simulation_S4_multiple_testing.R"  # FDR and power after BH adjustment
)

for (s in scripts) {
  message("Running ", s)
  local(source(fs::path("analysis", "simulation", "main", s), local = TRUE))
}
