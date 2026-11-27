# Breast tumor gene-expression analysis: Basal versus LumA

## Project question

Which gene entries differ in RNA expression between PAM50 Basal and LumA primary breast tumors in a selected TCGA-BRCA cohort? This is an exploratory comparison of 127 Basal and 46 LumA tumors. The input set was initially restricted to tumors with a single, clearly classified TP53 missense or truncating mutation. It is not an unrestricted set of all TCGA-BRCA tumors, and the primary comparison is between subtypes rather than between TP53 mutation types.

## Data sources and selection

RNA sequencing data were queried from the National Cancer Institute [Genomic Data Commons](https://portal.gdc.cancer.gov/) for project `TCGA-BRCA`, category `Transcriptome Profiling`, data type `Gene Expression Quantification`, workflow `STAR - Counts`, and `Primary Tumor`. The analysis uses the raw `unstranded` gene-count assay returned by `GDCprepare()`.

TP53 mutation labels came from a locally saved plot export from [cBioPortal](https://www.cbioportal.org/) for Breast Invasive Carcinoma (TCGA, PanCancer Atlas). The export used here has 994 rows and includes `Sample Id`, `TP53: Mutated vs Wild Type`, and `Mutations`. The normalized expression values present in the export were used only to define the original export and were **not** used as DESeq2 input. This sample set is conditioned on that export's available plotted data.

PAM50 subtype information was retrieved using `TCGAquery_subtype(tumor = "BRCA")`. The console identified the source as [Cell 2018](https://doi.org/10.1016/j.ccell.2018.03.014). Patient barcodes were matched at 12 characters; cBioPortal and GDC sample identifiers were matched at 15 characters. This matching does not alone establish that the mutation and RNA measurements were from the identical aliquot.

The preparation script selects straightforward single TP53 missense or truncating protein-change labels, requires a subtype and a single matching GDC count-file record, and excludes duplicated samples/patients under the project selection rules. The observed selection contained 203 missense and 100 truncating tumors. Mutation classes and protein-change labels were checked against cBioPortal annotations from the same source; that is a consistency check, not independent validation. The analysis then selects 127 Basal and 46 LumA tumors from those 303 samples.

## Files

```text
app.R                                Shiny viewer of the saved results
scripts/00_prepare_data.R            selection, GDC query and preparation
scripts/basal_vs_luma_analysis.R     QC, filtering, DESeq2 and figures
scripts/run_pipeline.R               runs the two scripts in order
README.md                            project documentation
.gitignore                           excludes data and generated files
```

The Shiny app displays the same analysis script. It explores a completed analysis; selecting a gene does not rerun DESeq2 and it does not accept new input datasets.

## Requirements

- R and RStudio; internet access for the GDC catalog, downloads and subtype information.
- Bioconductor packages: `TCGAbiolinks`, `SummarizedExperiment`, `DESeq2`.
- CRAN packages: `ggplot2`, `shiny`.

The tested analysis session used R 4.5.3, TCGAbiolinks 2.38.0, SummarizedExperiment 1.40.0, DESeq2 1.50.2 and ggplot2 4.0.3 on Windows. Shiny version 1.13.0 was checked separately. The analysis writes `results/basal_vs_luma/session_info.txt` locally. These version notes are not a complete locked environment.

## Input and execution

1. Obtain the cBioPortal TP53 plot export used for this project and place a local copy at `data/cbioportal_tp53_export.tsv`. The export contains sample-level information and is not included in GitHub. The original local export was named `plot (13).txt` and had the columns described above.
2. Install the required packages and open the project with the project folder as the working directory.
3. Run:

```r
source("scripts/run_pipeline.R")
```

The pipeline queries GDC, prepares the selected input files in `data/recreated/`, and runs the analysis. It may take time and require substantial storage and memory. If prior local reference files are present, the preparation script compares sample labels, barcodes, and unstranded counts with them; those comparisons are skipped if the reference files are absent.

After the pipeline finishes, start the local app:

```r
shiny::runApp()
```

**Reproducibility status:** The pipeline was tested after restarting R on the original computer, with the local cBioPortal export, existing GDC files, and earlier reference files available. It has not yet been tested from a fresh clone or without those local references. Exact instructions to recreate the original 994-row cBioPortal export and an independent fresh-clone test remain outstanding. A new export or a changed GDC catalog may produce a different cohort. Do not claim full fresh-clone reproducibility until these are verified.

## Analysis and outputs

The main script checks the sample/count alignment, calculates gene-assigned count QC, and retains genes with at least 10 counts in at least 46 samples. It creates a DESeq2 dataset with `~ subtype`, estimates size factors, uses a variance-stabilized transformation for PCA visualization, and compares Basal against LumA using DESeq2 on raw counts. Positive log2 fold changes indicate higher estimated expression in Basal.

Outputs are saved locally under `results/basal_vs_luma/`, including QC, filtering, PCA and volcano figures and gene-level result tables; the fitted model is stored locally under `data/`. In the tested run, 22,656 gene entries passed the count filter; 13,709 had adjusted p-value below 0.05, with no fold-change threshold. The app can additionally filter the displayed estimates by absolute fold change; this is not a separate test of a minimum effect.

## AI use and checks

The analysis and Shiny code were developed with AI assistance, informed by the course DESeq2 lab. The student selected the comparison, directed revisions, ran the code, and reviewed the output. State independently authored contributions only when they can be accurately identified. Checks included sample/count alignment, sample counts, cBioPortal-label consistency, raw-count comparisons with the earlier local dataset, filtering totals, gene annotation matching, QC/PCA inspection, and Shiny gene-selection and result-filter tests.

## Interpretation and limitations

PAM50 subtypes are expression-based, so expression differences are expected and this is not an independent validation of the subtype classifier. TP53-based selection, unequal subtype sizes, sample-level rather than proven aliquot-level matching, other tumor characteristics, and lack of independent validation limit generalization and causal claims. Fold-change estimates are unshrunken. Test results describe associations in this selected cohort, not proof that subtype causes an expression difference.

Raw and patient-level data and sample-level model objects should not be committed. The `.gitignore` is a safeguard, not a replacement for checking the exact files staged for publication.
