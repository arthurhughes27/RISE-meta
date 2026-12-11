# Main analysis: leave-one-trial-out cross-fitting of the composite surrogate.
# For each trial m (study):
#   1. run the RISE-Meta screening (stages 1 and 2, PI-based test) on the other trials;
#   2. take the top K modules ranked by the PI-based p-value (a fixed number of
#      modules, whatever their significance after BH correction);
#   3. combine them with the RISE-Meta weights lambda_j (strength x precision,
#      truncated at 0 for |mu_j| >= epsilon, normalised to a maximum of 1);
#   4. build the composite gamma in the held-out trial (modules standardised
#      within the trial) and estimate delta_gamma,m = U_Y,m - U_gamma,m and its SE.
# The held-out estimates are independent of the data used to build the composite.
# 95% Wald CIs; the CI has zero width when the SE is exactly 0 (all subjects of
# the trial concordant, e.g. small trials where every titer increased).

source(fs::path("analysis", "application", "application_setup.R"))

crossfit_file <- fs::path(app_results_folder, paste0("crossfit_LOTO_top", app_top_K, "_day", app_tp, ".rds"))

one_fold <- function(held_out) {
  message("Held-out trial: ", held_out)

  # 1-3. Screening and weights on the training trials
  screen <- run_screen(app_inputs, studies = setdiff(app_studies, held_out), test_target = "pi")
  meta <- screen$screening.metrics.meta %>%
    arrange(p.unadjusted) %>%
    mutate(rank = row_number())
  top <- meta %>%
    slice_head(n = app_top_K) %>%
    mutate(weight = pmax(weight, 0),
           weight = if (max(weight) > 0) weight / max(weight) else NA_real_)

  # 4. Composite in the held-out trial, built by rise.evaluate.meta (modules
  #    standardised within the trial, weighted sum). delta_gamma,m and its SE are
  #    computed from the composite with delta.calculate.extension, which also
  #    covers trials where the SE is exactly 0 (complete concordance between the
  #    composite and Y), for which rise.evaluate.meta returns no estimate.
  delta_gamma <- if (anyNA(top$weight)) {
    tibble(n = NA_integer_, u.y = NA_real_, u.s = NA_real_, delta = NA_real_, sd = NA_real_)
  } else {
    keep <- app_inputs$studyone == held_out
    ev <- suppressMessages(suppressWarnings(rise.evaluate.meta(
      yone = app_inputs$yone[keep], yzero = app_inputs$yzero[keep],
      sone = app_inputs$sone[keep, , drop = FALSE], szero = app_inputs$szero[keep, , drop = FALSE],
      studyone = app_inputs$studyone[keep], studyzero = app_inputs$studyzero[keep],
      alpha = app_alpha, epsilon.study = app_epsilon,
      epsilon.meta.mode = "user", epsilon.meta = app_epsilon,
      paired.all = TRUE, evaluate.weights = TRUE,
      screening.weights = select(top, marker, weight), markers = top$marker,
      return.forest.plot = FALSE, return.fit.plot = FALSE
    )))
    gamma <- ev$gamma.s[[held_out]]
    est <- delta.calculate.extension(
      yone = app_inputs$yone[keep], yzero = app_inputs$yzero[keep],
      sone = gamma$gamma.s.one, szero = gamma$gamma.s.zero, paired = TRUE
    )
    tibble(n = sum(keep), u.y = est$u.y, u.s = est$u.s,
           delta = est$delta.estimate, sd = est$sd.delta)
  }
  delta_gamma <- delta_gamma %>%
    mutate(ci.lower = delta - qnorm(0.975) * sd,
           ci.upper = delta + qnorm(0.975) * sd)

  list(
    estimate = tibble(held_out = held_out,
                      n_selected_BH = sum(meta$p.adjusted < app_alpha, na.rm = TRUE),
                      n_nonzero_weight = sum(top$weight > 0, na.rm = TRUE)) %>%
      bind_cols(delta_gamma),
    top = top %>% mutate(held_out = held_out, .before = 1) %>%
      select(held_out, rank, marker, mu.delta, tau2, p.unadjusted, p.adjusted, weight)
  )
}

if (file.exists(crossfit_file)) {
  crossfit <- readRDS(crossfit_file)
} else {
  folds <- lapply(app_studies, one_fold)
  crossfit <- list(
    estimates = bind_rows(lapply(folds, `[[`, "estimate")),
    top = bind_rows(lapply(folds, `[[`, "top"))
  )
  saveRDS(crossfit, crossfit_file)
}

# ---- Results --------------------------------------------------------------------

crossfit$estimates %>% print(n = Inf, width = Inf)
write_csv(crossfit$estimates, fs::path(app_results_folder, paste0("crossfit_LOTO_top", app_top_K, "_day", app_tp, ".csv")))
write_csv(crossfit$top, fs::path(app_results_folder, paste0("crossfit_LOTO_top", app_top_K, "_modules_day", app_tp, ".csv")))

# Number of folds in which each module is among the top K, and in which it
# receives a non-zero weight
module_frequency <- crossfit$top %>%
  group_by(marker) %>%
  summarise(n_folds = n(), n_folds_nonzero = sum(weight > 0), mean_weight = mean(weight),
            .groups = "drop") %>%
  arrange(desc(n_folds), desc(mean_weight))
print(module_frequency, n = Inf)

# ---- Figures --------------------------------------------------------------------

# Held-out estimates of delta_gamma,m (95% Wald CI), one row per fold
fig_delta <- crossfit$estimates %>%
  filter(!is.na(delta)) %>%
  mutate(held_out = fct_reorder(held_out, delta)) %>%
  ggplot(aes(x = delta, y = held_out)) +
  annotate("rect", xmin = -app_epsilon, xmax = app_epsilon, ymin = -Inf, ymax = Inf, fill = "grey90") +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_vline(xintercept = c(-app_epsilon, app_epsilon), linetype = "dashed", colour = "grey30") +
  geom_errorbar(aes(xmin = ci.lower, xmax = ci.upper), width = 0.25, orientation = "y", colour = "grey30") +
  geom_point(size = 3, shape = 15, colour = "#4D74B8") +
  scale_x_continuous(limits = c(-1, 1), breaks = seq(-1, 1, by = 0.25)) +
  labs(x = expression("Held-out " * hat(delta)[gamma * "," * m] == hat(U)[Y * "," * m] - hat(U)[gamma * "," * m]),
       y = "Held-out trial") +
  theme_app(base_size = 14) +
  theme(panel.grid.major.y = element_blank())
fig_delta
save_app_figure("Figure_application_crossfit_delta.pdf", fig_delta, width = 20, height = 12)

# Supplementary figure: top-K modules (and their weights) in each fold. Modules
# ordered by the number of folds in which they are among the top K; folds in the
# same order as the figure above. Blank cells: not among the top K in that fold.
fold_levels <- levels(fct_reorder(crossfit$estimates$held_out, crossfit$estimates$delta))
fig_modules <- crossfit$top %>%
  mutate(marker = factor(marker, levels = rev(module_frequency$marker)),
         held_out = factor(held_out, levels = fold_levels)) %>%
  ggplot(aes(x = held_out, y = marker, fill = weight)) +
  geom_tile(colour = "white") +
  scale_fill_gradient(low = "grey85", high = "#4D74B8", limits = c(0, 1),
                      name = expression("Weight " * hat(lambda)[j])) +
  labs(x = "Held-out trial", y = NULL) +
  theme_app() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
fig_modules
save_app_figure("WebFigure_application_crossfit_modules.pdf", fig_modules, width = 26, height = 14)
