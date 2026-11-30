# Differential gene expression in Basal and Luminal A breast tumors

## Project overview

This project compares gene expression between Basal-like and Luminal A primary breast tumors using TCGA breast cancer RNA-sequencing data. The analysis was performed in R with DESeq2, and the results can be explored in a Shiny app.

The research question is: **Which gene entries show different RNA expression between Basal-like and Luminal A tumors in this selected group of TCGA samples?**

The final analysis includes 127 Basal-like and 46 Luminal A tumors. These tumors were originally selected because they had a single, clearly classified missense or truncating TP53 mutation. The final comparison is between subtypes, not between mutation types. This selected cohort does not represent all TCGA breast tumors.

## Data sources and sample selection

| Input | Source | Use in this project |
| --- | --- | --- |
| Gene counts | [NCI Genomic Data Commons (GDC)](https://portal.gdc.cancer.gov/projects/TCGA-BRCA) | TCGA-BRCA primary tumor gene-expression quantification, workflow `STAR - Counts`; use the raw `unstranded` gene-count assay. |
| TP53 mutation information | [cBioPortal, Breast Invasive Carcinoma, TCGA PanCancer Atlas](https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018) | Original plot export used to identify samples with clear single missense or truncating TP53 annotations. |
| PAM50 subtype labels | `TCGAquery_subtype(tumor = "BRCA")` from TCGAbiolinks | Assign the available subtype information to the matching patients; the returned data identify [Berger et al. (2018)](https://doi.org/10.1016/j.ccell.2018.03.014) as a source. |

The cBioPortal export includes `Sample Id`, `TP53: Mutated vs Wild Type`, and `Mutations`. The plot export also contains normalized expression values, but these values were not used as input to DESeq2. Availability in that plot export affected the starting sample set. The original plot export, with 994 rows, is included as `data/cbioportal_tp53_export.tsv`.

The preparation script matches patient identifiers using the first 12 characters and cBioPortal/GDC sample identifiers using the first 15 characters. It requires a known subtype, one matching GDC count-file record, and no duplicate sample or patient under the selection rules. It sets aside other or unclear mutation annotations. This yielded 303 eligible tumors: 203 missense and 100 truncating. The analysis then selects 127 Basal and 46 Luminal A tumors. Sample-level matching does not establish that RNA and mutation data came from the exact same tissue aliquot.

## Project files

| File | Purpose |
| --- | --- |
| `scripts/00_prepare_data.R` | Reads the cBioPortal export, retrieves subtype labels, selects samples, queries GDC, and prepares the count dataset. |
| `scripts/basal_vs_luma_analysis.R` | Selects the two subtypes, checks and filters counts, runs DESeq2, and saves tables and figures. |
| `scripts/run_pipeline.R` | Runs the preparation and analysis scripts in order. |
| `scripts/check_project.sh` | Bash check of input files and saved outputs; does not rerun the analysis. |
| `app.R` | Opens the Shiny app to explore the completed results. |
| `data/cbioportal_tp53_export.tsv` | Original cBioPortal plot export used for sample selection. |
| `.gitignore` | Excludes downloaded GDC data and generated files from the repository. |

## Requirements

- R and RStudio, with an internet connection for GDC queries, data downloads and subtype information.
- CRAN packages: `BiocManager`, `ggplot2`, and `shiny`.
- Bioconductor packages: `TCGAbiolinks`, `SummarizedExperiment`, and `DESeq2`.
- Sufficient disk space and memory, and time for the GDC download and analysis.
- Bash and `awk` for the optional project checks below (for example, Git Bash on Windows).

The tested Windows analysis used R 4.5.3, TCGAbiolinks 2.38.0, SummarizedExperiment 1.40.0, DESeq2 1.50.2 and ggplot2 4.0.3. Shiny 1.13.0 was checked separately. These version notes do not constitute a locked software environment. The pipeline saves its session details in `results/basal_vs_luma/session_info.txt`.

## How to run the pipeline

### 1. Get the project files

Clone the GitHub repository using its **Code** button and Git clone URL, or download and extract the repository as a ZIP. Open the resulting project folder in RStudio.

On Windows, use a **short folder path**, for example a folder named `brca_project` directly under your Documents folder. A longer path caused GDC file extraction to fail during testing.

### 2. Set the working directory

In RStudio, select **Session → Set Working Directory → Choose Directory**, and select the project folder containing `README.md` and `app.R`. In the R console, run:

```r
getwd()
```

The displayed folder should be the project folder. The commands below use paths relative to it.

### 3. Install the packages

In the R console, run the following if the packages are not already installed:

```r
install.packages(c("BiocManager", "ggplot2", "shiny"))
BiocManager::install(c("TCGAbiolinks", "SummarizedExperiment", "DESeq2"))
```

### 4. Check the cBioPortal input

The original cBioPortal plot export is included in the project. [Open the cBioPortal input file](data/cbioportal_tp53_export.tsv), or find it at:

```text
data/cbioportal_tp53_export.tsv
```

The file is tab-delimited and contains the columns `Sample Id`, `TP53: Mutated vs Wild Type`, and `Mutations`. Check that it is present before continuing:

```r
file.exists("data/cbioportal_tp53_export.tsv")
```

The result should be `TRUE`.

### 5. Run the complete analysis

In the R console, run:

```r
source("scripts/run_pipeline.R")
```

The pipeline queries the GDC, downloads the required count files, prepares the data, and runs the analysis. The first run can take time and require substantial storage. It prints `Pipeline complete.` when it reaches the end. If earlier local reference files exist, the preparation script also checks against them; those optional checks are skipped in a fresh copy.

### 6. Check the files using Bash

In a Bash terminal opened in the project folder, run the input check before analysis:

```bash
bash scripts/check_project.sh
```

After the analysis, use the optional output check:

```bash
bash scripts/check_project.sh --results
```

The script checks that required files are present and nonempty, verifies required columns in the cBioPortal input, counts input rows, and, with `--results`, counts subtypes in the saved QC table. For the original dataset, the export has 994 rows and the saved QC table has 127 Basal and 46 LumA samples. The check does not download data, rerun R or DESeq2, validate statistical results, or prove that saved outputs are current.

### 7. Open the Shiny app

After the pipeline completes, run:

```r
shiny::runApp()
```

Use **Explore a gene** to choose a gene such as FOXC1 or PGR and view its saved DESeq2 result and normalized-count plot. The app also shows workflow figures and lets the user filter the saved results. Selecting a gene or changing a display filter does not rerun DESeq2; a fold-change display filter is not a separate statistical test of a minimum effect.

## Analysis workflow

1. **Prepare input:** Read the cBioPortal export, obtain subtype labels, apply the sample-selection rules, download GDC files, and prepare the raw unstranded gene counts.
2. **Select and check samples:** Keep the Basal and Luminal A tumors; verify that sample information matches the count matrix. Calculate gene-assigned counts and detected gene entries for each sample.
3. **Filter low-count genes:** Keep a gene entry if its raw count is at least 10 in at least 46 of the 173 samples. The 46 samples can come from either subtype. In the tested run, 60,660 entries were reduced to 22,656; no samples were removed by this filter.
4. **Prepare DESeq2 and PCA:** Create the dataset using `~ subtype`, estimate sample size factors, and use variance-stabilized data for PCA. The default PCA uses the 500 most variable gene entries.
5. **Compare expression:** Fit DESeq2 using the filtered raw counts and compare Basal versus Luminal A. A positive log2 fold change indicates higher estimated expression in Basal; a negative value indicates higher expression in Luminal A. Gene-level p-values are adjusted for multiple testing.
6. **Visualize and report:** Save a volcano plot, the complete results, significant results, and the top 10 entries by adjusted p-value. Inspect selected genes in the Shiny app.

## Outputs

The following files are created locally by the pipeline. The input cBioPortal export is included in the repository; downloaded GDC files and the generated outputs below are not.

| Path | Output |
| --- | --- |
| `data/recreated/brca_data.rds` | Prepared gene-count dataset for the 303 eligible tumors. |
| `data/recreated/sample_info.rds` | Corresponding sample information. |
| `data/basal_vs_luma_dds.rds` | Fitted DESeq2 dataset used by the Shiny app. |
| `results/basal_vs_luma/sample_qc.csv` | Sample-level QC measures. |
| `results/basal_vs_luma/deseq2_all_genes.csv` | All analyzed gene entries and DESeq2 results. |
| `results/basal_vs_luma/deseq2_significant_genes.csv` | Entries with an available adjusted p-value below 0.05. |
| `results/basal_vs_luma/top_10_genes.csv` | The first 10 significant entries by adjusted p-value. |
| `results/basal_vs_luma/session_info.txt` | Software and session information. |
| `results/basal_vs_luma/figures/01_quality_control.png` | Gene-assigned counts by subtype. |
| `results/basal_vs_luma/figures/02_gene_filtering.png` | Numbers of gene entries kept and removed. |
| `results/basal_vs_luma/figures/03_pca.png` | PCA of the two subtype groups. |
| `results/basal_vs_luma/figures/04_volcano.png` | Volcano plot of the DESeq2 results. |

In the tested run, 13,709 of the 22,656 gene entries had adjusted p-value below 0.05: 7,764 had positive and 5,945 had negative log2 fold changes. This count uses no minimum fold-change threshold. The specific values are expected only when the same input and compatible source data and software are used.

## Interpretation and AI assistance

PAM50 subtypes are based on expression patterns, so expression differences are expected. The results are exploratory associations in a TP53-selected cohort, not proof that subtype caused each difference or independent validation of the subtype classifier.

The analysis, Shiny code, and Bash check were developed with AI assistance. I selected the comparison, directed revisions, ran the code, and reviewed the output. Checks included sample/count alignment, sample counts, cBioPortal-label consistency, raw-count comparisons with the earlier local dataset, filtering totals, gene annotation matching, QC/PCA inspection, and Shiny gene-selection and result-filter tests.
