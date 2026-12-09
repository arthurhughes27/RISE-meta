# Master simulation script: runs all scenarios of the parametric simulation study.
# Each script caches its results in output/results/simulation/ and is skipped
# if the cached file exists (delete it to re-run). Shared settings are in
# simulation_settings.R and helper functions in R/simulation_functions.R.
# Main-text figures are saved as Figure_S*.pdf, supplementary figures as
# WebFigure_S*.pdf. Previous simulation scripts are kept in
# analysis/simulation/archive/.

scripts <- c(
  # Main text
  "main/simulation_S1_calibration.R",              # calibration (FPR) under the LFC
  "main/simulation_S2_power.R",                    # power for a perfect surrogate on average
  "main/simulation_S3_heterogeneity.R",            # CI- vs PI-based test under heterogeneity
  "main/simulation_S4_composite_weights.R",        # composite weights evaluated in new trials
  # Supplementary material
  "supplementary/simulation_S5_multiple_testing.R", # power and FDR by multiplicity correction
  "supplementary/simulation_S6_ipd_normality.R",   # stage-1 normality check with IPD
  "supplementary/simulation_S7_nonnormal_re.R",    # calibration with non-normal random effects
  "supplementary/simulation_S8_meta_model.R",      # calibration under FE / RE-z / RE-HKSJ
  "supplementary/simulation_S9_rejection_vs_mu.R"  # rejection rate as a function of mu_j
)

for (s in scripts) {
  message("Running ", s)
  local(source(fs::path("analysis", "simulation", s), local = TRUE))
}
