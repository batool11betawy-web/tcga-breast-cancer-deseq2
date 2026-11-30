#!/usr/bin/env bash
# Check the project inputs and, optionally, the completed analysis outputs.
# This script was developed with AI assistance.
# It does not run R, DESeq2, or download data.

set -eu
PATH="/usr/bin:$PATH"
project_dir="$(cd "$(dirname "$0")/.." && pwd)"
cd "$project_dir"

if [ "$#" -gt 1 ] || { [ "$#" -eq 1 ] && [ "$1" != "--results" ]; }; then
  echo "Usage: bash scripts/check_project.sh [--results]" >&2
  exit 1
fi

check_file() {
  if [ -s "$1" ]; then
    echo "OK: $1"
  else
    echo "Missing or empty: $1" >&2
    exit 1
  fi
}

echo "Checking project input files..."
check_file "README.md"
check_file "app.R"
check_file "scripts/00_prepare_data.R"
check_file "scripts/basal_vs_luma_analysis.R"
check_file "scripts/run_pipeline.R"
check_file "data/cbioportal_tp53_export.tsv"

# Verify the columns needed by the preparation script and count the data rows.
awk -F '\t' '
  NR == 1 {
    sub(/\r$/, "", $NF)
    for (i = 1; i <= NF; i++) {
      if ($i == "Sample Id") sample = 1
      if ($i == "TP53: Mutated vs Wild Type") status = 1
      if ($i == "Mutations") mutations = 1
    }
    if (!sample || !status || !mutations) {
      print "Missing required cBioPortal column(s)." > "/dev/stderr"
      exit 1
    }
    next
  }
  END {
    if (!sample || !status || !mutations) exit 1
    printf "cBioPortal export rows: %d\n", NR - 1
  }
' "data/cbioportal_tp53_export.tsv"

if [ "${1:-}" = "--results" ]; then
  echo "Checking saved analysis outputs..."
  check_file "results/basal_vs_luma/sample_qc.csv"
  check_file "results/basal_vs_luma/deseq2_all_genes.csv"
  check_file "results/basal_vs_luma/deseq2_significant_genes.csv"
  check_file "data/basal_vs_luma_dds.rds"
  for figure in 01_quality_control.png 02_gene_filtering.png 03_pca.png 04_volcano.png; do
    check_file "results/basal_vs_luma/figures/$figure"
  done

  # Count sample subtypes in the project-generated QC table.
  awk -F ',' '
    NR == 1 {
      for (i = 1; i <= NF; i++) {
        gsub(/"/, "", $i)
        if ($i == "subtype") subtype_col = i
      }
      if (!subtype_col) {
        print "Missing subtype column in sample_qc.csv." > "/dev/stderr"
        exit 1
      }
      next
    }
    {
      subtype = $subtype_col
      gsub(/["\r]/, "", subtype)
      if (subtype == "Basal") basal++
      else if (subtype == "LumA") luma++
      else other++
    }
    END {
      if (!subtype_col) exit 1
      printf "Basal samples: %d\nLumA samples: %d\nOther samples: %d\n", basal, luma, other
    }
  ' "results/basal_vs_luma/sample_qc.csv"
fi

echo "Check complete. This check does not rerun DESeq2 or verify statistical results."
