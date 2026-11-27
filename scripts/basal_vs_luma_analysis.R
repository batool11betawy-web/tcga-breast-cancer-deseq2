# ============================================================
# Differential gene expression in TCGA breast tumors
# Comparison: Basal vs LumA
#
# These samples were originally selected from tumors with
# missense or truncating TP53 mutations.
#
#The analysis code was developed with help of AI,
#using the the course DESeq2 part  as a guide 

# SECTION 1: Load and select the data

library(SummarizedExperiment)

# Read the prepared raw-count dataset and sample information
brca_data <- readRDS(
  "data/recreated/brca_data.rds"
)

sample_info <- readRDS(
  "data/recreated/sample_info.rds"
)


# Extract raw, unstranded gene counts
count_mat <- assay(brca_data, "unstranded")

# Confirm that sample information matches the count columns
stopifnot(
  identical(colnames(count_mat), rownames(sample_info))
)

# Select Basal and LumA samples
keep_samples <- as.character(sample_info$subtype) %in%
  c("Basal", "LumA")

sample_info <- sample_info[keep_samples, , drop = FALSE]
count_mat <- count_mat[, keep_samples, drop = FALSE]

# Set LumA as the reference group.
# Positive log2 fold changes will mean higher expression in Basal.
sample_info$subtype <- factor(
  as.character(sample_info$subtype),
  levels = c("LumA", "Basal")
)

# Check the selected data
stopifnot(
  identical(colnames(count_mat), rownames(sample_info)),
  !anyNA(sample_info$subtype),
  !anyDuplicated(colnames(count_mat)),
  !anyNA(count_mat),
  all(count_mat >= 0),
  all(count_mat == floor(count_mat))
)

cat("\nSelected samples by subtype:\n")
print(table(sample_info$subtype))

cat("\nCount-matrix dimensions:\n")
print(dim(count_mat))

cat("\nSection 1 complete.\n")
# ============================================================
# SECTION 2: Quality control of raw counts
# ============================================================

library(ggplot2)

# Create folders for this analysis
dir.create(
  "results/basal_vs_luma/figures",
  recursive = TRUE,
  showWarnings = FALSE
)

# Calculate QC measures for each sample
qc <- data.frame(
  sample_id = colnames(count_mat),
  subtype = sample_info$subtype,
  gene_assigned_counts_millions = colSums(count_mat) / 1e6,
  genes_detected = colSums(count_mat > 0)
)

cat("\nGene-assigned counts per sample, in millions:\n")
print(summary(qc$gene_assigned_counts_millions))

cat("\nNumber of genes detected per sample:\n")
print(summary(qc$genes_detected))

# Plot gene-assigned counts by subtype
qc_plot <- ggplot(
  qc,
  aes(
    x = subtype,
    y = gene_assigned_counts_millions,
    colour = subtype
  )
) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(
    position = position_jitter(width = 0.15, seed = 613),
    alpha = 0.6,
    size = 1.6
  ) +
  labs(
    title = "Gene-assigned counts by breast cancer subtype",
    x = "Breast cancer subtype",
    y = "Gene-assigned counts (millions)"
  ) +
  theme_minimal() +
  theme(legend.position = "none")

print(qc_plot)

# Save the plot and sample-level QC table locally
ggsave(
  "results/basal_vs_luma/figures/01_quality_control.png",
  plot = qc_plot,
  width = 7,
  height = 5,
  dpi = 300
)

write.csv(
  qc,
  "results/basal_vs_luma/sample_qc.csv",
  row.names = FALSE
)

cat("\nSection 2 complete: QC plot and table saved.\n")

# ============================================================
# SECTION 3: Filter low-count genes
# ============================================================

min_count <- 10

# The size of the smaller subtype group
min_samples <- min(table(sample_info$subtype))

# Keep gene entries with enough counts across the samples
keep_genes <- rowSums(count_mat >= min_count) >= min_samples

count_filtered <- count_mat[
  keep_genes,
  ,
  drop = FALSE
]

cat("\nMinimum count:", min_count, "\n")
cat("Minimum number of samples:", min_samples, "\n")
cat("Gene entries before filtering:", nrow(count_mat), "\n")
cat("Gene entries after filtering:", nrow(count_filtered), "\n")
cat("Samples after filtering:", ncol(count_filtered), "\n")

# Show how many gene entries were kept and removed
filter_summary <- data.frame(
  status = c("Kept", "Removed"),
  gene_entries = c(
    sum(keep_genes),
    sum(!keep_genes)
  )
)

filter_plot <- ggplot(
  filter_summary,
  aes(x = status, y = gene_entries, fill = status)
) +
  geom_col() +
  labs(
    title = "Gene entries before DESeq2",
    x = "Filtering result",
    y = "Number of gene entries"
  ) +
  theme_minimal() +
  theme(legend.position = "none")

print(filter_plot)

ggsave(
  "results/basal_vs_luma/figures/02_gene_filtering.png",
  plot = filter_plot,
  width = 6,
  height = 5,
  dpi = 300
)

cat("\nSection 3 complete: filtered counts and plot prepared.\n")

# ============================================================
# SECTION 4: Prepare DESeq2 and explore the samples
# ============================================================

library(DESeq2)

# Create the DESeq2 object from the filtered raw counts
dds <- DESeqDataSetFromMatrix(
  countData = count_filtered,
  colData = sample_info,
  design = ~ subtype
)

cat("\nDESeq2 object dimensions:\n")
print(dim(dds))

cat("\nAnalysis design:\n")
print(design(dds))

# Estimate normalization factors
dds <- estimateSizeFactors(dds)

cat("\nNormalization factor summary:\n")
print(summary(sizeFactors(dds)))

# Transform the data for PCA visualization
# The later DESeq2 test still uses the raw counts.
vsd <- vst(dds, blind = TRUE)

pca_data <- plotPCA(
  vsd,
  intgroup = "subtype",
  returnData = TRUE
)

percent_variance <- round(
  100 * attr(pca_data, "percentVar")
)

pca_plot <- ggplot(
  pca_data,
  aes(x = PC1, y = PC2, colour = subtype)
) +
  geom_point(size = 2.5, alpha = 0.8) +
  labs(
    title = "PCA of Basal and LumA breast tumors",
    x = paste0("PC1: ", percent_variance[1], "%"),
    y = paste0("PC2: ", percent_variance[2], "%"),
    colour = "Subtype"
  ) +
  theme_minimal()

print(pca_plot)

ggsave(
  "results/basal_vs_luma/figures/03_pca.png",
  plot = pca_plot,
  width = 7,
  height = 5,
  dpi = 300
)

cat("\nSection 4 complete: DESeq2 object and PCA prepared.\n")

# ============================================================
# SECTION 5: Differential expression with DESeq2
# ============================================================

# Fit the DESeq2 model
dds <- DESeq(dds)

# Compare Basal with LumA
res <- results(
  dds,
  contrast = c("subtype", "Basal", "LumA"),
  alpha = 0.05
)

cat("\nDESeq2 summary: Basal vs LumA\n")
summary(res)

# Convert results to a table
results_table <- as.data.frame(res)
results_table$gene_id <- rownames(results_table)

# Add gene names from the prepared TCGA dataset
gene_annotation <- data.frame(
  gene_id = rownames(brca_data),
  gene_name = as.character(rowData(brca_data)$gene_name),
  stringsAsFactors = FALSE
)

stopifnot(!anyDuplicated(gene_annotation$gene_id))

gene_match <- match(
  results_table$gene_id,
  gene_annotation$gene_id
)

cat("\nGene IDs without an annotation match:",
    sum(is.na(gene_match)), "\n")

results_table$gene_name <- gene_annotation$gene_name[gene_match]

# Sort results by adjusted p-value
results_table <- results_table[
  order(results_table$padj, na.last = TRUE),
  ,
  drop = FALSE
]

# Select gene entries with adjusted p-value below 0.05
significant_results <- results_table[
  !is.na(results_table$padj) &
    results_table$padj < 0.05,
  ,
  drop = FALSE
]

cat(
  "\nGene entries with adjusted p-value < 0.05:",
  nrow(significant_results),
  "\n"
)

# Save result tables and the fitted model
write.csv(
  results_table,
  "results/basal_vs_luma/deseq2_all_genes.csv",
  row.names = FALSE
)

write.csv(
  significant_results,
  "results/basal_vs_luma/deseq2_significant_genes.csv",
  row.names = FALSE
)

saveRDS(
  dds,
  "data/basal_vs_luma_dds.rds"
)

cat("\nSection 5 complete: DESeq2 results saved.\n")

# ============================================================
# SECTION 6: Volcano plot
# ============================================================

# Keep entries with values that can be shown on the plot
volcano_data <- results_table[
  !is.na(results_table$padj) &
    is.finite(results_table$log2FoldChange),
  ,
  drop = FALSE
]

# Classify entries using the adjusted p-value and direction
volcano_data$status <- "Not significant"

volcano_data$status[
  volcano_data$padj < 0.05 &
    volcano_data$log2FoldChange > 0
] <- "Higher in Basal"

volcano_data$status[
  volcano_data$padj < 0.05 &
    volcano_data$log2FoldChange < 0
] <- "Lower in Basal"

# Avoid taking log10 of zero if an adjusted p-value is
# smaller than R can represent
volcano_data$minus_log10_padj <- -log10(
  pmax(volcano_data$padj, .Machine$double.xmin)
)

volcano_plot <- ggplot(
  volcano_data,
  aes(
    x = log2FoldChange,
    y = minus_log10_padj,
    colour = status
  )
) +
  geom_point(alpha = 0.5, size = 1.2) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +
  scale_colour_manual(
    values = c(
      "Higher in Basal" = "#C94C4C",
      "Lower in Basal" = "#3D6CC9",
      "Not significant" = "grey70"
    )
  ) +
  labs(
    title = "Differential expression: Basal vs LumA",
    x = "Log2 fold change: Basal vs LumA",
    y = "-log10(adjusted p-value)",
    colour = "Result"
  ) +
  theme_minimal()

print(volcano_plot)

ggsave(
  "results/basal_vs_luma/figures/04_volcano.png",
  plot = volcano_plot,
  width = 8,
  height = 6,
  dpi = 300
)

cat("\nSection 6 complete: volcano plot saved.\n")
# ============================================================
# SECTION 7: Show the top results
# ============================================================

# Read the saved significant results, sorted by adjusted p-value
significant_results <- read.csv(
  "results/basal_vs_luma/deseq2_significant_genes.csv",
  stringsAsFactors = FALSE
)

top_results <- head(significant_results, 10)

cat("\nTop 10 gene entries by adjusted p-value:\n")

print(
  top_results[
    ,
    c(
      "gene_name",
      "gene_id",
      "baseMean",
      "log2FoldChange",
      "padj"
    )
  ],
  row.names = FALSE
)

write.csv(
  top_results,
  "results/basal_vs_luma/top_10_genes.csv",
  row.names = FALSE
)

cat("\nSection 7 complete: top results saved.\n")

