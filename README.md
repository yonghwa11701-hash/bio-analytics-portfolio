# Bio-Analytics Portfolio: Molecular & Cell Biology + Genomics

A reproducible, end-to-end portfolio implementing the essential analytical skills and software workflows used in modern molecular biology, cell biology, and genomics laboratories (Python, R/Bioconductor, Excel automation, sequence/plasmid bioinformatics, microscopy segmentation, and research management).

## Tool Coverage Matrix

| Lab Skill / Tool Category | Industry / Academic Equivalents | Implementation in This Repo |
| :--- | :--- | :--- |
| **Statistical Analysis & Dose-Response** | GraphPad Prism, R, Excel, Python | `01-assay-stats-and-prism-plots/` (4PL IC50 + bootstrap 95% CI, Livak $2^{-\Delta\Delta C_t}$ qPCR, Shapiro/Levene/ANOVA/Dunnett/Tukey/Kruskal-Wallis, formatted `.xlsx` export, R `ggplot2` + Illustrator-ready `.svg`) |
| **Genomics & Bulk RNA-seq** | R / Bioconductor (`DESeq2`), `ggplot2` | `02-rnaseq-deseq2-and-genomics/` (real peer-reviewed `airway` dataset, paired `~ cell + dex` negative-binomial GLM, Volcano, PCA QC, MA plot, Python VST Z-score DEG heatmap) |
| **Bioinformatics, Plasmids & Phylogeny** | BLAST, SnapGene, Geneious Prime, MEGA | `03-sequence-plasmid-and-phylogeny/` (Smith-Waterman local alignment, 6-frame ORF finder, circular plasmid restriction digest & virtual agarose gel, primer $T_m$, Jukes-Cantor + UPGMA phylogeny & Newick export) |
| **Fluorescence Microscopy & Cell Analysis** | ImageJ / FIJI, QuPath, `scikit-image` | `04-microscopy-cell-segmentation/` (multi-FOV DAPI + Ki-67 watershed nuclear segmentation, single-cell morphology & proliferation index, plus equivalent FIJI `.ijm` macro) |
| **Research Management & Reproducibility** | Zotero, Benchling / Obsidian ELN | `05-research-management-and-eln/` (Zotero-ready `.bib` methods library, ELN experiment template, and zero-hand-typed auto-compiled `REPORT.md`) |

## Quick Start

Run the entire Python + R pipeline and verification test suite:

```bash
chmod +x run_all.sh
./run_all.sh
```

Or run individual modules via `make`:

```bash
make project1   # Wet-lab assays (Python + R + Excel)
make project2   # Real DESeq2 airway RNA-seq analysis (R + Python)
make project3   # Sequence alignment, plasmid map, virtual gel & phylogeny
make project4   # Fluorescence microscopy segmentation & quantification
make report     # Compile authoritative REPORT.md from JSON outputs
make test       # Run pytest verification suite
```

## Directory Structure

```text
bio-analytics-portfolio/
├── 01-assay-stats-and-prism-plots/    # 4PL IC50, qPCR ddCt, ANOVA/Dunnett, R ggplot2, Excel
├── 02-rnaseq-deseq2-and-genomics/     # Real Bioconductor DESeq2 analysis of airway dataset
├── 03-sequence-plasmid-and-phylogeny/ # Plasmid map, virtual gel, Smith-Waterman, UPGMA tree
├── 04-microscopy-cell-segmentation/   # Watershed nuclear segmentation + FIJI .ijm macro
├── 05-research-management-and-eln/    # Zotero BibTeX, ELN template, auto-generated REPORT.md
├── tests/                             # Automated pytest verification suite
├── Makefile
├── pyproject.toml
└── run_all.sh
```
