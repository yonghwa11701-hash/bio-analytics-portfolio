# Bio-Analytics Portfolio: Molecular & Cell Biology + Genomics

A reproducible, end-to-end portfolio implementing the essential analytical skills and software workflows used in modern molecular biology, cell biology, and genomics laboratories—benchmarked on **real published public datasets** (NCBI GenBank/RefSeq, Bioconductor `airway`, Livak & Schmittgen RT-qPCR, Moffat et al. fluorescence microscopy, and Ruifrok & Johnston H&E/DAB IHC) alongside synthetic ground-truth verification tests.

## Real Published Datasets & Tool Coverage Matrix

| Module | Real Published Benchmark Dataset(s) | Lab-Software Equivalents | Implementation |
| :--- | :--- | :--- | :--- |
| **`01-assay-stats-and-prism-plots/`** | **Livak & Schmittgen (2001)** *Methods* / **Ahmed & Kim (2018)** *PeerJ* (`ct1.csv`, real human brain vs. kidney *c-myc*/*GAPDH* RT-qPCR) + synthetic 4PL ground truth | GraphPad Prism, R (`ggplot2`), Excel, Python | 4PL IC50 with Prism log-scale Student-$t$ 95% CIs, Livak $2^{-\Delta\Delta C_t}$ cross-verified between Python & R (`aov`/`TukeyHSD`), formatted multi-sheet `.xlsx` |
| **`02-rnaseq-deseq2-and-genomics/`** | **Himes et al. (2014)** *PLOS ONE* (`airway`, GEO `GSE52778`, 8 paired human airway smooth-muscle samples) | R / Bioconductor (`DESeq2`), `ggplot2` | Paired `~ cell + dex` negative-binomial GLM, `rowData` HGNC annotation, Volcano, PCA QC, MA plot, Python VST Z-score heatmap |
| **`03-sequence-plasmid-and-phylogeny/`** | **NCBI GenBank `U55762.1`** (real `pEGFP-N1`, 4,733 bp mammalian expression plasmid) + **7 NCBI RefSeq vertebrate *MT-CYB* orthologs** (`1,137 bp` codon-aligned) | SnapGene, Geneious Prime, BLAST, MEGA | Circular plasmid ORF finder (`EGFP` 239 aa, `KanR/NeoR` 264 aa), restriction digests (Type II + Type IIS both strands) & virtual 1% agarose gel, Smith-Waterman Sanger alignment, Jukes-Cantor + UPGMA phylogeny & Newick export |
| **`04-microscopy-cell-segmentation/`** | **Moffat et al. (2006)** *Cell* (CC-0 real human fluorescence mitosis) + **Ruifrok & Johnston (2001)** (real colon H&E/DAB IHC) + 6-FOV synthetic Ki-67 ground truth | ImageJ / FIJI, QuPath, `scikit-image` | SNR-gated Otsu + watershed nuclear segmentation, HED color deconvolution (`rgb2hed`), mitotic & DAB+ quantification, plus crash-safe FIJI `.ijm` macro |
| **`05-research-management-and-eln/`** | Zero-hand-typed automated reporting + full BibTeX library | Zotero, Benchling / Obsidian ELN | Zotero-ready `methods_library.bib`, ELN markdown template, auto-compiled `REPORT.md` |

## Quick Start

```bash
chmod +x run_all.sh
./run_all.sh
```

To re-fetch the public benchmark files from NCBI / GitLab / GitHub:

```bash
.venv/bin/python scripts/fetch_real_datasets.py
```

Or run individual modules via `make`:

```bash
make project1   # Real Livak 2001 RT-qPCR + 4PL IC50 + R ggplot2 + Excel
make project2   # Real Bioconductor DESeq2 airway RNA-seq (R + Python)
make project3   # Real pEGFP-N1 plasmid map/gel + real vertebrate MT-CYB phylogeny
make project4   # Real Moffat 2006 fluorescence + Ruifrok 2001 IHC + synthetic Ki-67 validation
make report     # Compile authoritative REPORT.md from pipeline JSON outputs
make test       # Run pytest unit, regression, and cross-language verification suite
```

## Licence

The code is released under the [MIT License](LICENSE). The third-party datasets and images listed above keep their own terms and are not covered by it.
