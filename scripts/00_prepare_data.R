# ============================================================
# Prepare TCGA breast cancer data
#
# The data-preparation code was developed with AI assistance.
# The cBioPortal export is kept locally and is not uploaded.
# ============================================================

library(TCGAbiolinks)

# SECTION 1: Read the local cBioPortal export

mutation_info <- read.delim(
  "data/cbioportal_tp53_export.tsv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Check that the columns required for selection are present
stopifnot(
  all(
    c(
      "Sample Id",
      "TP53: Mutated vs Wild Type",
      "Mutations"
    ) %in% names(mutation_info)
  )
)

cat("\nRows in the cBioPortal export:", nrow(mutation_info), "\n")

# SECTION 2: Obtain breast cancer subtype information

subtype_data <- TCGAquery_subtype(tumor = "BRCA")

stopifnot(
  all(
    c("patient", "BRCA_Subtype_PAM50") %in%
      names(subtype_data)
  ),
  !anyDuplicated(subtype_data$patient)
)

cat("Rows in the subtype table:", nrow(subtype_data), "\n")

# SECTION 3: Query the GDC catalog for count files

query_counts <- GDCquery(
  project = "TCGA-BRCA",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  sample.type = "Primary Tumor"
)

count_files <- getResults(query_counts)

stopifnot(
  "cases" %in% names(count_files),
  nrow(count_files) > 0
)

cat("Count-file records in the GDC catalog:", nrow(count_files), "\n")
cat("\nInitial data-preparation checks complete.\n")

# ============================================================
# SECTION 4: Recreate the preliminary sample selection
# ============================================================

# Make a table with the information needed for selection
selection <- data.frame(
  sample_id = as.character(mutation_info[["Sample Id"]]),
  mutation_status = as.character(
    mutation_info[["TP53: Mutated vs Wild Type"]]
  ),
  mutation_label = trimws(
    as.character(mutation_info[["Mutations"]])
  ),
  stringsAsFactors = FALSE
)

# The first 12 characters identify the TCGA patient
selection$patient_id <- substr(selection$sample_id, 1, 12)

# Classify clear, single protein-change labels
amino_acid <- "[ACDEFGHIKLMNPQRSTVWY]"

missense_pattern <- paste0(
  "^TP53: ", amino_acid, "[0-9]+", amino_acid, "$"
)

nonsense_pattern <- paste0(
  "^TP53: ", amino_acid, "[0-9]+\\*$"
)

frameshift_pattern <- "^TP53: [^,;]+fs\\*[0-9?]+$"

selection$mutation_type <- "Other_or_unclear"

is_mutated <- !is.na(selection$mutation_status) &
  selection$mutation_status == "Mutated"

selection$mutation_type[
  is_mutated &
    !is.na(selection$mutation_label) &
    grepl(missense_pattern, selection$mutation_label)
] <- "Missense"

selection$mutation_type[
  is_mutated &
    !is.na(selection$mutation_label) &
    (
      grepl(nonsense_pattern, selection$mutation_label) |
        grepl(frameshift_pattern, selection$mutation_label)
    )
] <- "Truncating"

# Match PAM50 subtype information by patient ID
selection$subtype <- as.character(
  subtype_data$BRCA_Subtype_PAM50[
    match(selection$patient_id, subtype_data$patient)
  ]
)

selection$subtype[trimws(selection$subtype) == ""] <- NA

# Count GDC records matching each 15-character sample ID
gdc_sample_ids <- substr(
  as.character(count_files$cases),
  1,
  15
)

files_per_sample <- table(gdc_sample_ids)

selection$count_file_records <- as.integer(
  files_per_sample[
    match(selection$sample_id, names(files_per_sample))
  ]
)

selection$count_file_records[
  is.na(selection$count_file_records)
] <- 0L

# Flag duplicate sample or patient IDs
selection$duplicate_sample <-
  duplicated(selection$sample_id) |
  duplicated(selection$sample_id, fromLast = TRUE)

selection$duplicate_patient <-
  duplicated(selection$patient_id) |
  duplicated(selection$patient_id, fromLast = TRUE)

# Keep samples meeting the original screening rules
keep_selection <- !is.na(selection$sample_id) &
  !is.na(selection$patient_id) &
  !is.na(selection$subtype) &
  selection$count_file_records == 1 &
  !selection$duplicate_sample &
  !selection$duplicate_patient &
  selection$mutation_type %in% c("Missense", "Truncating")

prepared_samples <- selection[
  keep_selection,
  ,
  drop = FALSE
]

cat("\nRecreated mutation groups:\n")
print(table(prepared_samples$mutation_type))

cat("\nRecreated subtype counts:\n")
print(table(prepared_samples$subtype))

# ============================================================
# ============================================================
# SECTION 5: Check the recreated selection
# ============================================================

stopifnot(
  nrow(prepared_samples) > 0,
  !anyDuplicated(prepared_samples$sample_id),
  !anyDuplicated(prepared_samples$patient_id)
)

# If an earlier sample file is available, compare against it.
# A first-time user may not have this file yet.
reference_file <- "data/mutation_type_pilot_sample_info.rds"

if (file.exists(reference_file)) {
  
  original_samples <- readRDS(reference_file)
  
  stopifnot(!anyDuplicated(original_samples$sample_id))
  
  same_sample_ids <- setequal(
    prepared_samples$sample_id,
    original_samples$sample_id
  )
  
  cat(
    "\nSame sample IDs as the original analysis:",
    same_sample_ids,
    "\n"
  )
  
  if (!same_sample_ids) {
    stop(
      "Sample IDs differ from the original analysis. ",
      "Investigate before continuing."
    )
  }
  
  original_order <- match(
    prepared_samples$sample_id,
    original_samples$sample_id
  )
  
  same_groups <- identical(
    as.character(prepared_samples$mutation_type),
    as.character(original_samples$mutation_type[original_order])
  )
  
  same_subtypes <- identical(
    as.character(prepared_samples$subtype),
    as.character(original_samples$subtype[original_order])
  )
  
  cat("Same mutation groups:", same_groups, "\n")
  cat("Same subtypes:", same_subtypes, "\n")
  
  if (!same_groups || !same_subtypes) {
    stop(
      "Sample labels differ from the original analysis. ",
      "Investigate before continuing."
    )
  }
  
} else {
  
  cat(
    "\nNo earlier sample file found; ",
    "comparison with an earlier run was skipped.\n"
  )
}

cat("\nSample-selection check complete.\n")

# ============================================================
# SECTION 6: Query the selected RNA count files
# ============================================================

# Match the selected sample IDs to the GDC catalog
selected_files <- count_files[
  match(prepared_samples$sample_id, gdc_sample_ids),
  ,
  drop = FALSE
]

stopifnot(
  nrow(selected_files) == nrow(prepared_samples),
  !anyNA(selected_files$id),
  !anyDuplicated(selected_files$id),
  identical(
    substr(as.character(selected_files$cases), 1, 15),
    prepared_samples$sample_id
  )
)

cat("\nSelected sample count:", nrow(prepared_samples), "\n")
cat("Selected count-file records:", nrow(selected_files), "\n")

# If the earlier sample file exists, compare the RNA barcodes
# with those used in that run.
if (file.exists(reference_file)) {
  
  same_rna_barcodes <- setequal(
    as.character(selected_files$cases),
    rownames(original_samples)
  )
  
  cat(
    "Same RNA barcodes as the original run:",
    same_rna_barcodes,
    "\n"
  )
  
  if (!same_rna_barcodes) {
    stop(
      "RNA barcodes differ from the original run. ",
      "Investigate before continuing."
    )
  }
}

# Query GDC for the selected RNA samples
query_prepared <- GDCquery(
  project = "TCGA-BRCA",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  sample.type = "Primary Tumor",
  barcode = as.character(selected_files$cases)
)

queried_files <- getResults(query_prepared)

same_file_records <- setequal(
  as.character(queried_files$id),
  as.character(selected_files$id)
)

cat("Records returned by the new query:", nrow(queried_files), "\n")
cat("Query matches selected file records:", same_file_records, "\n")

if (
  nrow(queried_files) != nrow(selected_files) ||
  !same_file_records
) {
  stop("The query did not return the expected records.")
}

cat("\nSelected-file query complete.\n")

# ============================================================
# SECTION 7: Download and prepare the selected count files
# ============================================================

# Download any required files into the local GDCdata folder
GDCdownload(
  query = query_prepared,
  method = "api",
  directory = "data/GDCdata",
  files.per.chunk = 20
)

# Prepare the selected files as a SummarizedExperiment
recreated_brca <- GDCprepare(
  query = query_prepared,
  directory = "data/GDCdata"
)

cat("\nRecreated dataset dimensions:\n")
print(dim(recreated_brca))

# Check that the raw-count assay is present
stopifnot(
  "unstranded" %in%
    SummarizedExperiment::assayNames(recreated_brca)
)

recreated_counts <- SummarizedExperiment::assay(
  recreated_brca,
  "unstranded"
)

# Match the prepared data columns to the selected sample table
recreated_sample_ids <- substr(
  colnames(recreated_counts),
  1,
  15
)

stopifnot(
  !anyDuplicated(recreated_sample_ids),
  setequal(recreated_sample_ids, prepared_samples$sample_id),
  !anyNA(recreated_counts),
  all(recreated_counts >= 0),
  all(recreated_counts == floor(recreated_counts))
)

recreated_info <- prepared_samples[
  match(recreated_sample_ids, prepared_samples$sample_id),
  ,
  drop = FALSE
]

# The sample-information rows must follow the count columns
rownames(recreated_info) <- colnames(recreated_counts)

stopifnot(
  identical(rownames(recreated_info), colnames(recreated_counts))
)

cat("\nRecreated mutation groups:\n")
print(table(recreated_info$mutation_type))

cat("\nRecreated subtype counts:\n")
print(table(recreated_info$subtype))

# ============================================================
# SECTION 8: Compare with the earlier local dataset, if present
# ============================================================

original_data_file <- "data/mutation_type_pilot_brca.rds"

if (file.exists(original_data_file)) {
  
  original_brca <- readRDS(original_data_file)
  
  original_counts <- SummarizedExperiment::assay(
    original_brca,
    "unstranded"
  )
  
  # Check gene IDs and sample barcodes before comparing counts
  same_genes <- identical(
    rownames(recreated_counts),
    rownames(original_counts)
  )
  
  same_rna_columns <- setequal(
    colnames(recreated_counts),
    colnames(original_counts)
  )
  
  cat("\nSame gene IDs and order:", same_genes, "\n")
  cat("Same RNA sample barcodes:", same_rna_columns, "\n")
  
  if (!same_genes || !same_rna_columns) {
    stop("The recreated dataset does not match the earlier dataset.")
  }
  
  # Compare the unstranded raw counts sample by sample
  original_column_order <- match(
    colnames(recreated_counts),
    colnames(original_counts)
  )
  
  same_counts <- all(
    vapply(
      seq_len(ncol(recreated_counts)),
      function(i) {
        identical(
          as.numeric(recreated_counts[, i]),
          as.numeric(original_counts[, original_column_order[i]])
        )
      },
      logical(1)
    )
  )
  
  cat("Same unstranded raw counts:", same_counts, "\n")
  
  if (!same_counts) {
    stop("The recreated raw counts differ from the earlier dataset.")
  }
  
} else {
  
  cat(
    "\nNo earlier prepared dataset found; ",
    "comparison with an earlier run was skipped.\n"
  )
}

# ============================================================
# SECTION 9: Save the recreated inputs separately
# ============================================================

dir.create(
  "data/recreated",
  recursive = TRUE,
  showWarnings = FALSE
)

saveRDS(
  recreated_brca,
  "data/recreated/brca_data.rds"
)

saveRDS(
  recreated_info,
  "data/recreated/sample_info.rds"
)

cat("\nRecreated input files saved in data/recreated.\n")