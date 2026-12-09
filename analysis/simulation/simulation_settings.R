# Shared settings for the parametric simulation study (Section 4).
# Sourced at the top of each scenario script.

library(SurrogateRank) # devel version pinned in renv.lock (commit 596db98)
library(tidyverse)
library(patchwork)

source(fs::path("R", "simulation_functions.R"))

# Global seed (each scenario derives its own seeds from this)
sim_seed <- 08012025

# Equivalence margin and nominal level
epsilon <- 0.1
alpha <- 0.05

# Number of independent markers per simulation cell (S1-S3)
J = 100000

# Number of trials
M_grid <- c(3, 10, 25)

# Within-trial SD sigma_{m,j}, relative to epsilon (trial-level scenarios)
sigma_rel_grid <- c(0.5, 1, 2)

# Trial sizes (subjects per trial, split equally between arms) for the
# individual-level check of the within-trial estimates (S6)
nm_grid <- c(10, 50, 250)

# Between-trial SD tau_j, relative to epsilon
tau_rel_grid <- c(0, 0.5, 1, 2)

# Nominal levels for calibration plots
alpha_grid <- c(1e-4, 1e-3, 0.01, 0.05, 0.1, 0.5)

# Parallel fitting: half the cores, as elsewhere in the repo (mclapply forks,
# so 1 core on Windows)
n_cores <- if (.Platform$OS.type == "windows") 1 else max(1, parallel::detectCores() %/% 2)

# Output folders
sim_results_folder <- fs::path("output", "results", "simulation")
sim_figures_folder <- fs::path("output", "figures", "simulation")
for (f in c(sim_results_folder, sim_figures_folder)) {
  dir.create(f, recursive = TRUE, showWarnings = FALSE)
}

# Manuscript figure folders (the LaTeX project, synced with PLMlatex via git):
# main-text figures (Figure_*) and supplementary figures (WebFigure_*)
ms_figures_folder <- fs::path("manuscript", "latex", "graphics", "simulation")
ms_web_figures_folder <- fs::path("manuscript", "latex", "graphics", "supplementary", "simulation")

# Save a figure to the output folder and copy it to the manuscript folder
save_sim_figure <- function(filename, plot, width, height, units = "cm") {
  out <- fs::path(sim_figures_folder, filename)
  ggsave(out, plot, width = width, height = height, units = units)
  ms_folder <- if (startsWith(filename, "WebFigure")) ms_web_figures_folder else ms_figures_folder
  dir.create(ms_folder, recursive = TRUE, showWarnings = FALSE)
  file.copy(out, fs::path(ms_folder, filename), overwrite = TRUE)
  invisible(out)
}


# Plot styling shared across figures
test_cols <- c("CI-based" = "#4D74B8", "PI-based" = "#BD0087")

theme_sim <- function(base_size = 14) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "#f0f0f0", colour = "black"),
      legend.position = "right",
      plot.title = element_text(hjust = 0.5)
    )
}

# Facet labeller for the number of trials
label_M <- function(x) paste0("M == ", x)
