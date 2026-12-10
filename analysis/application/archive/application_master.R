# Archived master application script (previous version of the application): runs all archived application scripts
# Main manuscript
source(fs::path("analysis", "application", "archive", "main", "application_lowDim.R"))
source(fs::path("analysis", "application", "archive", "main", "application_highDim.R"))

# Supporting information
source(fs::path("analysis", "application", "archive", "supplementary", "application_supplementary_FE.R"))
source(fs::path("analysis", "application", "archive", "supplementary", "application_supplementary_geneset.R"))
