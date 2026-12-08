# Molecular & Cell Biology + Genomics Portfolio — Automated Results Report

> Every numerical value below is loaded directly from pipeline-generated JSON artifacts (`assay_summary.json`, `rnaseq_metrics.json`, `bioinformatics_summary.json`, `microscopy_summary.json`).

## 1. Wet-Lab Assay Statistics & Dose-Response (`01-assay-stats-and-prism-plots`)

### A. Real Published RT-qPCR Benchmark (Livak & Schmittgen 2001 / Ahmed & Kim 2018)
- **Source:** Livak & Schmittgen (2001) Methods 25:402-408 / Ahmed & Kim (2018) PeerJ 6:e4473 (ct1.csv)
- **Target / Reference:** `c-myc` normalized to `GAPDH` ($n = 6$ per tissue; control = Brain)
- **Relative Expression ($2^{-\Delta\Delta C_t}$):** Brain = 1.005, Kidney = 5.651 $\pm$ 0.446 (mean $\log_2$ FC = 2.495)
- **Statistics (on $\log_2$ FC):** Welch $t = 30.561$, $p = 3.467e-10$; Mann-Whitney $U = 36.0$, $p = 0.0022$

### B. Synthetic Ground-Truth 4PL IC50 Benchmark
| Compound | Status | IC50 (uM) | 95% CI (uM) | Hill Slope | R^2 |
| :--- | :---: | ---: | :---: | ---: | ---: |
| Compound_A (Potent) | ok | 0.0816 | 0.0749 – 0.0889 | 1.36 | 0.9959 |
| Compound_B (Moderate) | ok | 0.7843 | 0.6746 – 0.9117 | 1.08 | 0.9913 |
| Compound_C (Weak) | ok | 6.2127 | 3.9508 – 9.7694 | 0.98 | 0.9796 |

### C. Multi-Group RT-qPCR CDKN1A Induction (Python + R Cross-Check)
- **Recommended Test (assumption-checked on $\log_2$ FC):** One-way ANOVA + Dunnett/Tukey
- **One-way ANOVA:** $F = 174.04$, $p = 7.327e-18$ (cross-verified with R `aov()`)
- **Kruskal-Wallis (non-parametric check):** $H = 26.57$, $p = 2.428e-05$

| Treatment vs Vehicle | Dunnett Statistic | p-value | Significance |
| :--- | ---: | ---: | :---: |
| Compound_A_0.1uM | 14.74 | 2.220e-15 | **** |
| Compound_A_1.0uM | 22.10 | < 1e-15 | **** |
| Compound_B_1.0uM | 8.34 | 1.150e-08 | **** |
| Compound_C_1.0uM | 1.11 | 6.425e-01 | ns |

## 2. Real Bulk RNA-seq Differential Expression (`02-rnaseq-deseq2-and-genomics`)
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

## 3. Real Plasmid Mapping & Vertebrate Phylogenetics (`03-sequence-plasmid-and-phylogeny`)
- **Real Plasmid:** `pEGFP-N1` (GenBank U55762.1, 4,733 bp, GC = 53.48%, 3 ORFs $\ge$ 150 aa including real EGFP 239 aa & KanR/NeoR 264 aa)
- **Virtual Double Digest (`BamHI + NotI`, excises EGFP):** [3992, 741] bp
- **Virtual 4-Cut Diagnostic Digest (`NcoI`):** [1904, 1809, 703, 317] bp
- **Sanger Local Alignment vs Real EGFP CDS (Smith-Waterman):** Score = 231, Identity = 96.72% over 122 bp
- **Real Vertebrate *MT-CYB* Phylogeny (7 NCBI RefSeq taxa, 1137 bp codon-aligned):** Jukes-Cantor distance *H. sapiens* vs *P. troglodytes* = 0.12509, vs *M. musculus* = 0.30774, vs *G. gallus* = 0.33062, vs *D. rerio* = 0.39777
- **Newick Tree:** `(Danio_rerio:0.19473,(Gallus_gallus:0.16740,((Mus_musculus:0.09003,Rattus_norvegicus:0.09003):0.06841,(Macaca_mulatta:0.11880,(Homo_sapiens:0.06255,Pan_troglodytes:0.06255):0.05626):0.03964):0.00897):0.02732);`

## 4. Real & Ground-Truth Microscopy Cell Quantification (`04-microscopy-cell-segmentation`)
### A. Real Published Microscopy Benchmarks
- **Human Mitosis Fluorescence (`Moffat et al. 2006, Cell`, CC-0):** 270 segmented human nuclei, 19 condensed mitotic figures (mitotic index = 7.04%)
- **Colon Tissue H&E/DAB IHC (`Ruifrok & Johnston 2001`):** 146 Hematoxylin-segmented nuclei after HED color deconvolution, 47 DAB+ (32.19%)

### B. Synthetic Ground-Truth Validation (6 FOVs, DAPI + Ki-67)
- **Segmented Nuclei:** 298 across 6 FOVs (mean count accuracy = 96.13%, Ki-67+ MAE = 0.92 percentage points)
- **Ki-67 Proliferation Index:** DMSO Control = 71.24% $\pm$ 0.86% vs Compound A 1 uM = 26.95% $\pm$ 8.45% (Welch $t = 9.028$, $p = 0.0113$)

## 5. References
All methods and dataset citations are stored in Zotero-ready BibTeX format at `05-research-management-and-eln/references/methods_library.bib`.
