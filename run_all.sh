#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT_DIR"

export MPLCONFIGDIR="${MPLCONFIGDIR:-/tmp/bio-analytics-mpl-cache}"
PYTHON=".venv/bin/python"

echo "=== [1/5] Project 1: Wet-Lab Assay Statistics, Dose-Response & Prism Plots (Python + R + Excel) ==="
"$PYTHON" 01-assay-stats-and-prism-plots/run_assays.py
Rscript 01-assay-stats-and-prism-plots/r_scripts/prism_style_analysis.R

echo "=== [2/5] Project 2: Bulk RNA-seq Differential Expression (R/Bioconductor DESeq2 + airway) ==="
Rscript 02-rnaseq-deseq2-and-genomics/deseq2_airway_analysis.R
"$PYTHON" 02-rnaseq-deseq2-and-genomics/summarize_rnaseq.py

echo "=== [3/5] Project 3: Sequence Alignment, Plasmid Restriction Mapping & Phylogenetics ==="
"$PYTHON" 03-sequence-plasmid-and-phylogeny/run_bioinformatics.py

echo "=== [4/5] Project 4: Fluorescence Microscopy Cell Segmentation & Quantification ==="
"$PYTHON" 04-microscopy-cell-segmentation/run_microscopy.py

echo "=== [5/5] Project 5: Building Auto-Generated Reproducible Summary Report ==="
"$PYTHON" 05-research-management-and-eln/build_report.py

echo "=== Running Test Suite ==="
"$PYTHON" -m pytest -v

echo "=== All projects completed successfully! ==="
