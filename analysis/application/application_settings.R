# Pre-specified settings for the influenza vaccine application (day 7).
# Fixed before looking at the surrogacy results; sourced by the application
# scripts and by the descriptive scripts that describe the application data.

# Timepoint (days after vaccination) of the gene expression measurement;
# baseline expression is taken at day 0
app_tp <- 7

# Clinical endpoint: HAI titer, the mean over the three strains of each study's
# trivalent vaccine formulation, in every study. Studies without HAI are excluded
# (SDY80, where participants also received the pandemic H1N1 vaccine, so the
# intervention differs). U_Y,m = P(post-vaccination titer > pre-vaccination titer)
# within subject
app_response <- "hai"

# Trials are entire studies (study_accession); no study is excluded for its size
app_min_participants <- 1

# Equivalence margin, fixed in advance (not estimated from the data)
app_epsilon <- 0.2

# Candidate markers: Blood Transcriptional Modules, summarised by the mean
# expression of their genes
app_geneset_definition <- "BTM"
app_aggregation_function <- mean

# Significance level (BH-adjusted, across modules) and number of top-ranked
# modules combined in the leave-one-trial-out analysis
app_alpha <- 0.05
app_top_K <- 10
