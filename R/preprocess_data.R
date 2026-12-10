# Function to pre-process the IS2 dataframe to extract valid participants for a given timepoint,
# and performing sample splitting if desired
#   response         : immune response used as the clinical endpoint, chosen per study
#                      (the same assay for all participants of a study):
#                      "nAb.priority" (nAb where available, otherwise HAI; used in the
#                      archived application), "hai.priority" (HAI where available,
#                      otherwise nAb), "hai" or "nAb" (only that assay)
# The assay used is returned in the column response_assay.
#   min.participants : studies with fewer participants are removed (the default of 6
#                      reproduces the archived application; 1 keeps all studies)
preprocess_data = function(df,
                           tp,
                           screen.fraction = 1,
                           seed = 12345,
                           response = c("nAb.priority", "hai.priority", "hai", "nAb"),
                           min.participants = 6) {
  response <- match.arg(response)
  set.seed(seed)
  
  # Gene columns present in the data with no missing values
  gene_names <- df %>%
    select(a1cf:zzz3) %>%
    select(where( ~ !any(is.na(.)))) %>%
    colnames()
  
  # Define the timepoints to keep
  timepoints_to_keep <- c(0, tp)
  
  # Define the studies to use neutralising antibody response
  nab_studies = df %>%
    dplyr::select(study_accession,
                  immResp_mean_nAb_pre_value,
                  immResp_mean_hai_pre_value) %>%
    # filter(is.na(immResp_mean_hai_pre_value)) %>% # uncomment to take HAI as priority
    filter(!is.na(immResp_mean_nAb_pre_value)) %>%
    pull(study_accession) %>%
    unique()
  hai_studies <- df %>%
    filter(!is.na(immResp_mean_hai_pre_value)) %>%
    pull(study_accession) %>%
    unique()
  if (response == "hai.priority") nab_studies <- setdiff(nab_studies, hai_studies)
  if (response == "hai") nab_studies <- character(0)
  if (response == "nAb") nab_studies <- unique(df$study_accession)
  
  # Filter only inactivated influenza vaccine participants
  df_filtered <- df  %>%
    filter(vaccine_name == "Influenza (IN)")
  
  # Filter for only the timepoints we care about
  df_filtered <- df_filtered %>%
    filter(study_time_collected %in% timepoints_to_keep)
  
  # Define pre and post vaccination responses (nAb or HAI)
  df_filtered <- df_filtered %>%
    mutate(
      response_pre = ifelse(
        study_accession %in% nab_studies,
        immResp_mean_nAb_pre_value,
        immResp_mean_hai_pre_value
      ),
      response_post = ifelse(
        study_accession %in% nab_studies,
        immResp_mean_nAb_post_value,
        immResp_mean_hai_post_value
      ),
      response_assay = ifelse(study_accession %in% nab_studies, "nAb", "HAI")
    )
  
  # Filter any participants lacking immune responses
  df_filtered = df_filtered %>%
    filter(!is.na(response_pre), !is.na(response_post))
  
  
  # Remove participants lacking expression data at at least one timepoint
  df_filtered = df_filtered %>%
    group_by(participant_id) %>%
    filter(sum(study_time_collected == 0) == 1,
           sum(study_time_collected == tp) == 1)  %>%
    ungroup()
  
  # Remove studies with fewer than min.participants participants
  df_filtered = df_filtered %>%
    group_by(study_accession) %>%
    filter(length(unique(participant_id)) >= min.participants) %>%
    ungroup()
  
  # Select relevant columns to keep
  df_filtered = df_filtered %>%
    dplyr::select(
      participant_id,
      study_accession,
      study_time_collected,
      response_pre,
      response_post,
      response_assay,
      all_of(gene_names)
    ) %>%
    arrange(participant_id)
  
  # Subsampling if desired
  if (!(screen.fraction %in% c(0, 1))) {
    # Sample 66% of participants per study for training; remainder becomes test set
    train_indices <- df_filtered %>%
      distinct(study_accession, participant_id) %>%
      group_by(study_accession) %>%
      slice_sample(prop = screen.fraction) %>%
      ungroup()
    
    df_train <- df_filtered %>%
      semi_join(train_indices, by = c("study_accession", "participant_id"))
    
    df_test <- df_filtered %>%
      anti_join(train_indices, by = c("study_accession", "participant_id"))
  } else if (screen.fraction == 1) {
    df_train <- df_filtered
    
    df_test = NULL
  } else if (screen.fraction == 0) {
    df_train <- NULL
    
    df_test = df_filtered
  }
  
  res = list(
    "df.full" = df_filtered,
    "df.screen" = df_train,
    "df.evaluate" = df_test
  )
  
  return(res)
}
