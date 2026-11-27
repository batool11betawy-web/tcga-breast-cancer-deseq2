# ============================================================
# Run the TCGA breast cancer analysis pipeline
#
# This pipeline was developed with AI assistance.
# It expects the cBioPortal export to be present locally.
# ============================================================

# Check that the required local export is available
if (!file.exists("data/cbioportal_tp53_export.tsv")) {
  stop(
    "The local cBioPortal export is missing: ",
    "data/cbioportal_tp53_export.tsv"
  )
}

cat("\nStarting data preparation...\n")

# Prepare and check the selected TCGA data
source("scripts/00_prepare_data.R")

cat("\nStarting Basal versus LumA analysis...\n")

# Run QC, filtering, PCA, DESeq2, and result plots
source("scripts/basal_vs_luma_analysis.R")

# Save software information locally for documentation
writeLines(
  capture.output(sessionInfo()),
  "results/basal_vs_luma/session_info.txt"
)

cat("\nPipeline complete.\n")