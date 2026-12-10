# Setup for the day-7 influenza application: folders, helpers and RISE-Meta inputs at the BTM level.
# Sourced by the application scripts; the inputs are cached in
# output/results/application/ (delete the file to rebuild them).
# Settings (timepoint, endpoint, margin, gene sets) are in application_settings.R.

library(tidyverse)
library(SurrogateRank)

source(fs::path("analysis", "application", "application_settings.R"))
for (f in c("preprocess_data.R", "extract_rise_inputs.R", "aggregate_to_geneset.R")) {
  source(fs::path("R", f))
}

# Output folders and the manuscript figure folders (LaTeX project):
# main-text figures go to graphics/application, supplementary figures to
# graphics/supplementary/application
app_results_folder <- fs::path("output", "results", "application")
app_figures_folder <- fs::path("output", "figures", "application")
ms_app_figures_folder <- fs::path("manuscript", "latex", "graphics", "application")
ms_app_web_figures_folder <- fs::path("manuscript", "latex", "graphics", "supplementary", "application")
for (f in c(app_results_folder, app_figures_folder)) {
  dir.create(f, recursive = TRUE, showWarnings = FALSE)
}

# Parallel computing: half the cores (mclapply forks, so 1 core on Windows)
app_n_cores <- if (.Platform$OS.type == "windows") 1 else max(1, parallel::detectCores() %/% 2)

# Save a figure to the output folder and copy it to the manuscript folder
# (WebFigure_* to the supplementary folder, others to the main-text folder)
save_app_figure <- function(filename, plot, width, height, units = "cm") {
  out <- fs::path(app_figures_folder, filename)
  ggsave(out, plot, width = width, height = height, units = units)
  ms_folder <- if (startsWith(filename, "WebFigure")) ms_app_web_figures_folder else ms_app_figures_folder
  dir.create(ms_folder, recursive = TRUE, showWarnings = FALSE)
  file.copy(out, fs::path(ms_folder, filename), overwrite = TRUE)
  invisible(out)
}

# ---- RISE-Meta inputs ----------------------------------------------------------

app_inputs_file <- fs::path(app_results_folder, paste0("inputs_day", app_tp, "_", app_geneset_definition, ".rds"))

if (file.exists(app_inputs_file)) {
  app_inputs <- readRDS(app_inputs_file)
} else {
  df <- readRDS(fs::path("data", "hipc_merged_all_noNorm.rds"))
  GS_list <- readRDS(fs::path("data", paste0(app_geneset_definition, "_processed.rds")))

  df_app <- preprocess_data(
    df = df,
    tp = app_tp,
    response = app_response,
    min.participants = app_min_participants
  )[["df.full"]]
  rm(df)

  gene_names <- df_app %>% select(a1cf:zzz3) %>% colnames()

  # Rows are sorted by participant within each timepoint, so pre- and
  # post-vaccination rows are aligned (paired design)
  app_inputs <- extract_rise_inputs(
    df = df_app,
    predictor_names = gene_names,
    genesets = GS_list[["genesets"]],
    geneset_names = GS_list[["geneset.names.descriptions"]],
    aggregation_function = app_aggregation_function
  )
  stopifnot(identical(app_inputs$studyone, app_inputs$studyzero))
  app_inputs$response_assay <- df_app %>%
    filter(study_time_collected == 0) %>%
    distinct(study_accession, response_assay)
  saveRDS(app_inputs, app_inputs_file)
}

app_studies <- unique(app_inputs$studyone)
app_modules <- colnames(app_inputs$sone)

# Run rise.screen.meta with the application settings on a subset of studies
# (default: all), returning the screening metrics of every module and the
# package's screening plot of the top 20 modules (gamma.s.plot$screen.plot).
run_screen <- function(inputs, studies = unique(inputs$studyone), test_target = "pi") {
  keep <- inputs$studyone %in% studies
  rise.screen.meta(
    yone = inputs$yone[keep], yzero = inputs$yzero[keep],
    sone = inputs$sone[keep, , drop = FALSE], szero = inputs$szero[keep, , drop = FALSE],
    studyone = inputs$studyone[keep], studyzero = inputs$studyzero[keep],
    alpha = app_alpha,
    epsilon.meta.mode = "user", epsilon.meta = app_epsilon,
    epsilon.study = app_epsilon, # only used for the within-study tests (not reported)
    p.correction = "BH", test.target = test_target,
    test = "knha", meta.analysis.method = "RE", alternative = "two.sided",
    paired.all = TRUE, n.cores = app_n_cores,
    weight.mode = "diff.epsilon", normalise.weights = TRUE,
    return.all.screen = TRUE, return.all.weights = TRUE,
    return.screen.plot = TRUE, screen.plot.topN = 20, screen.plot.point.estimate = FALSE,
    return.forest.plot = FALSE, return.fit.plot = FALSE,
    return.study.similarity.plot = FALSE, return.evaluate.results = FALSE
  )
}


# ---- Plot helpers ----------------------------------------------------------------

theme_app <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(panel.grid.minor = element_blank(),
          plot.title = element_text(hjust = 0.5))
}
