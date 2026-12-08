.PHONY: all project1 project2 project3 project4 report test clean

PYTHON := .venv/bin/python
RSCRIPT := Rscript

all: project1 project2 project3 project4 report test

project1:
	$(PYTHON) 01-assay-stats-and-prism-plots/run_assays.py
	$(RSCRIPT) 01-assay-stats-and-prism-plots/r_scripts/prism_style_analysis.R

project2:
	$(RSCRIPT) 02-rnaseq-deseq2-and-genomics/deseq2_airway_analysis.R
	$(PYTHON) 02-rnaseq-deseq2-and-genomics/summarize_rnaseq.py

project3:
	$(PYTHON) 03-sequence-plasmid-and-phylogeny/run_bioinformatics.py

project4:
	$(PYTHON) 04-microscopy-cell-segmentation/run_microscopy.py

report:
	$(PYTHON) 05-research-management-and-eln/build_report.py

test:
	$(PYTHON) -m pytest -v

clean:
	rm -rf 01-assay-stats-and-prism-plots/outputs/*
	rm -rf 02-rnaseq-deseq2-and-genomics/outputs/*
	rm -rf 03-sequence-plasmid-and-phylogeny/outputs/*
	rm -rf 04-microscopy-cell-segmentation/outputs/*
	rm -f 05-research-management-and-eln/REPORT.md
