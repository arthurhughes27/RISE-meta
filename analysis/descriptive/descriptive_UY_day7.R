# Estimated treatment effect on the clinical endpoint, U_Y, in each study of the
# day-7 influenza application.
#
# Data: participants with gene expression at day 0 and day 7 and HAI titers
# (or nAb titers in studies without HAI)
# before and after vaccination (settings in analysis/application/application_settings.R).
# Each study is one trial. The design is paired (pre/post vaccination in the
# same subject), so, as in SurrogateRank::delta.calculate.extension(paired = TRUE),
#   U_Y,m = mean_i [ 1{Y_post,i > Y_pre,i} + 0.5 * 1{Y_post,i = Y_pre,i} ],
# with standard error SD(kernel) / sqrt(n_m) and a 95% Wald CI (truncated to [0, 1]).
# U_Y,m = 0.5 means no effect of vaccination on the titer; trial-level surrogacy
# requires the U_Y,m to vary across trials.

library(tidyverse)

source(fs::path("R", "preprocess_data.R"))
source(fs::path("analysis", "application", "application_settings.R"))

# Paths
processed_data_folder <- "data"
descriptive_results_folder <- fs::path("output", "results", "descriptive")
descriptive_figures_folder <- fs::path("output", "figures", "descriptive")
ms_figures_folder <- fs::path("manuscript", "latex", "graphics", "supplementary", "descriptive")
for (f in c(descriptive_results_folder, descriptive_figures_folder, ms_figures_folder)) {
  dir.create(f, recursive = TRUE, showWarnings = FALSE)
}

# ---- Data --------------------------------------------------------------------

df <- readRDS(fs::path(processed_data_folder, "hipc_merged_all_noNorm.rds"))

df_app <- preprocess_data(
  df = df,
  tp = app_tp,
  response = app_response,
  min.participants = app_min_participants
)[["df.full"]]
rm(df)

# One row per participant: pre- and post-vaccination responses
responses <- df_app %>%
  filter(study_time_collected == 0) %>%
  distinct(participant_id, study_accession, response_assay, response_pre, response_post)

# ---- Estimate U_Y per study --------------------------------------------------

# Paired U-statistic kernel: 1 if the titer increased, 0.5 if unchanged, 0 if decreased
uy_study <- responses %>%
  mutate(kernel = (response_post > response_pre) + 0.5 * (response_post == response_pre)) %>%
  group_by(study_accession, response_assay) %>%
  summarise(
    n = n(),
    u_y = mean(kernel),
    se = sd(kernel) / sqrt(n),
    prop_increase = mean(response_post > response_pre),
    prop_tie = mean(response_post == response_pre),
    prop_decrease = mean(response_post < response_pre),
    .groups = "drop"
  ) %>%
  mutate(
    ci_lower = pmax(u_y - qnorm(0.975) * se, 0),
    ci_upper = pmin(u_y + qnorm(0.975) * se, 1)
  ) %>%
  arrange(u_y, n)

# Spread of the estimates across studies (unweighted)
uy_summary <- uy_study %>%
  summarise(
    n_studies = n(),
    n_participants = sum(n),
    mean_u_y = mean(u_y),
    sd_u_y = sd(u_y),
    min_u_y = min(u_y),
    max_u_y = max(u_y),
    n_studies_se_zero = sum(se == 0) # all titers increased (or all tied): Wald SE is 0
  )

print(uy_study, n = Inf)
print(uy_summary)

write_csv(uy_study, fs::path(descriptive_results_folder, paste0("UY_by_study_day", app_tp, ".csv")))

# ---- Figure ------------------------------------------------------------------

study_levels <- uy_study$study_accession # ordered by estimated U_Y

fig_uy <- uy_study %>%
  mutate(study_accession = factor(study_accession, levels = study_levels)) %>%
  ggplot(aes(x = u_y, y = study_accession)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = ci_lower, xmax = ci_upper), width = 0.25, orientation = "y", colour = "grey30") +
  geom_point(size = 3, shape = 15, colour = "#4D74B8") +
  geom_text(aes(x = 1.04, label = paste0("n = ", n)), hjust = 0, size = 3.5) +
  scale_x_continuous(breaks = seq(0, 1, by = 0.1), limits = c(NA, 1.13),
                     expand = expansion(mult = c(0.02, 0))) +
  coord_cartesian(clip = "off") +
  labs(x = expression("Estimated " * U[Y * "," * m] * " (antibody titer, post vs pre vaccination)"),
       y = "Study") +
  theme_minimal(base_size = 14) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank())

fig_uy

fig_name <- paste0("WebFigure_UY_day", app_tp, ".pdf")
ggsave(fs::path(descriptive_figures_folder, fig_name), fig_uy, width = 20, height = 12, units = "cm")
file.copy(fs::path(descriptive_figures_folder, fig_name), fs::path(ms_figures_folder, fig_name),
          overwrite = TRUE)
