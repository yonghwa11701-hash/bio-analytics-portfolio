# Molecular & Cell Biology + Genomics Portfolio — Automated Results Report

> Every numerical value below is loaded directly from pipeline-generated JSON artifacts (`assay_summary.json`, `rnaseq_metrics.json`, `bioinformatics_summary.json`, `microscopy_summary.json`).

## 1. Wet-Lab Assay Statistics & Dose-Response (`01-assay-stats-and-prism-plots`)

### 4-Parameter Logistic (4PL) IC50 Summary
| Compound | IC50 (uM) | 95% Bootstrap CI (uM) | Hill Slope | R^2 |
| :--- | ---: | :---: | ---: | ---: |
| Compound_A (Potent) | 0.0816 | 0.0763 – 0.0875 | 1.36 | 0.9959 |
| Compound_B (Moderate) | 0.7843 | 0.7085 – 0.8619 | 1.08 | 0.9913 |
| Compound_C (Weak) | 6.2127 | 4.4925 – 9.6478 | 0.98 | 0.9796 |

### RT-qPCR CDKN1A Relative Expression (Livak $2^{-\Delta\Delta C_t}$)
- **Recommended Test (assumption-checked on $\log_2$ FC):** One-way ANOVA + Dunnett/Tukey
- **One-way ANOVA:** $F = 174.04$, $p = 7.327e-18$
- **Kruskal-Wallis (non-parametric check):** $H = 26.57$, $p = 2.428e-05$

| Treatment vs Vehicle | Dunnett Statistic | p-value | Significance |
| :--- | ---: | ---: | :---: |
| Compound_A_0.1uM | 14.74 | 0.000e+00 | **** |
| Compound_A_1.0uM | 22.10 | 0.000e+00 | **** |
| Compound_B_1.0uM | 8.34 | 5.092e-08 | **** |
| Compound_C_1.0uM | 1.11 | 6.425e-01 | ns |

## 2. Bulk RNA-seq Differential Expression (`02-rnaseq-deseq2-and-genomics`)
- **Dataset:** airway (Himes et al. 2014, PLOS ONE; Bioconductor)
- **Model Design:** `~ cell + dex (trt vs untrt)` across 8 samples
- **Genes:** 63,677 raw → 16,596 tested after low-count filtering
- **Significant DEGs (`padj < 0.05`):** 4,099 total (511 upregulated and 489 downregulated at $|\log_2\text{FC}| \ge 1$)
- **PCA Variance Explained:** PC1 = 47.5%, PC2 = 23.8%

### Top 5 Differentially Expressed Genes
| Ensembl ID | Symbol | Base Mean | log2 Fold Change | Adjusted p-value |
| :--- | :--- | ---: | ---: | ---: |
| `ENSG00000152583` | SPARCL1 | 998.3 | 4.57 | 3.58e-132 |
| `ENSG00000165995` | CACNB2 | 495.7 | 3.29 | 8.60e-132 |
| `ENSG00000120129` | DUSP1 | 3413.0 | 2.95 | 1.22e-124 |
| `ENSG00000101347` | SAMHD1 | 12718.3 | 3.76 | 1.88e-124 |
| `ENSG00000189221` | MAOA | 2344.1 | 3.35 | 2.57e-119 |

## 3. Sequence Alignment, Plasmid Mapping & Phylogenetics (`03-sequence-plasmid-and-phylogeny`)
- **Plasmid:** `pBioPort-EGFP` (4,854 bp, GC = 51.3%, 4 ORFs $\ge$ 150 aa)
- **Virtual Double Digest (`BamHI + XhoI`):** [4128, 726] bp
- **Sanger Local Alignment (Smith-Waterman):** Score = 230, Identity = 97.5% over 120 bp
- **Phylogeny (7 vertebrate taxa, 600 bp):** Jukes-Cantor distance *Homo sapiens* vs *Pan troglodytes* = 0.03935, vs *Danio rerio* = 0.3915
- **Newick Tree:** `(Danio_rerio:0.20230,(Gallus_gallus:0.14965,((Macaca_mulatta:0.02947,(Homo_sapiens:0.01967,Pan_troglodytes:0.01967):0.00980):0.06057,(Mus_musculus:0.03674,Rattus_norvegicus:0.03674):0.05330):0.05961):0.05265);`

## 4. Fluorescence Microscopy Cell Quantification (`04-microscopy-cell-segmentation`)
- **Fields of View (FOVs):** 6 (298 total segmented nuclei)
- **Mean Watershed Count Accuracy vs Ground Truth:** 96.13%
- **Ki-67 Proliferation Index (DMSO Control):** 71.24% $\pm$ 0.86%
- **Ki-67 Proliferation Index (Compound A 1 uM):** 26.95% $\pm$ 8.45%
- **Welch's t-test:** $t = 9.028$, $p = 0.0113$

## 5. References
All methods citations are stored in Zotero-ready BibTeX format at `05-research-management-and-eln/references/methods_library.bib`.
