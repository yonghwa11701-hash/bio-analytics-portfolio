#!/usr/bin/env Rscript
# Project 2: Bulk RNA-seq Differential Expression Analysis using Bioconductor DESeq2
# Real peer-reviewed dataset: airway (Himes et al., 2014, PLOS ONE) — Dexamethasone in human airway smooth muscle cells

suppressPackageStartupMessages({
  library(DESeq2)
  library(airway)
  library(ggplot2)
  library(RColorBrewer)
})

out_dir <- file.path("02-rnaseq-deseq2-and-genomics", "outputs")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Load real airway SummarizedExperiment (4 paired cell lines x 2 conditions: untrt vs trt)
data("airway", package = "airway")
airway$dex <- relevel(airway$dex, ref = "untrt")

dds <- DESeqDataSet(airway, design = ~ cell + dex)

# Pre-filter low-count genes (>= 10 counts in at least 3 samples)
keep <- rowSums(counts(dds) >= 10) >= 3
n_genes_raw <- nrow(dds)
dds <- dds[keep, ]
n_genes_filtered <- nrow(dds)

# Fit negative binomial GLM & Wald test
dds <- DESeq(dds)
res <- results(dds, contrast = c("dex", "trt", "untrt"), alpha = 0.05)
res_df <- as.data.frame(res)
res_df$ensembl_id <- rownames(res_df)
res_df <- res_df[order(res_df$padj), ]

# Annotate well-known canonical glucocorticoid-response Ensembl IDs in Himes et al. 2014
known_symbols <- c(
  "ENSG00000152583" = "SPARCL1",
  "ENSG00000165995" = "CACNB2",
  "ENSG00000120129" = "DUSP1",
  "ENSG00000101347" = "SAMHD1",
  "ENSG00000189221" = "MAOA",
  "ENSG00000179094" = "PER1",
  "ENSG00000109906" = "ZBTB16",
  "ENSG00000157214" = "STEAP2",
  "ENSG00000163884" = "KLF15",
  "ENSG00000178695" = "KCTD12",
  "ENSG00000148175" = "STOM",
  "ENSG00000162614" = "NEXN"
)
res_df$gene_symbol <- ifelse(res_df$ensembl_id %in% names(known_symbols),
                             known_symbols[res_df$ensembl_id], "")

res_df$status <- "Not Significant"
sig_up <- !is.na(res_df$padj) & res_df$padj < 0.05 & res_df$log2FoldChange >= 1.0
sig_dn <- !is.na(res_df$padj) & res_df$padj < 0.05 & res_df$log2FoldChange <= -1.0
res_df$status[sig_up] <- "Up (padj<0.05, log2FC>=1)"
res_df$status[sig_dn] <- "Down (padj<0.05, log2FC<=-1)"

write.csv(res_df, file.path(out_dir, "deseq2_results.csv"), row.names = FALSE)
write.csv(head(res_df, 25), file.path(out_dir, "deseq2_top25_degs.csv"), row.names = FALSE)

# Variance-stabilizing transformation for PCA & top-gene expression matrix
vsd <- vst(dds, blind = FALSE)
pca_data <- plotPCA(vsd, intgroup = c("dex", "cell"), returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"), 1)
write.csv(pca_data, file.path(out_dir, "pca_coordinates.csv"), row.names = FALSE)

# Export VST matrix of top 20 DEGs for downstream Python heatmap
top20_ids <- head(res_df$ensembl_id[!is.na(res_df$padj)], 20)
vst_top20 <- as.data.frame(assay(vsd)[top20_ids, ])
vst_top20$ensembl_id <- rownames(vst_top20)
vst_top20$label <- ifelse(vst_top20$ensembl_id %in% names(known_symbols),
                          paste0(known_symbols[vst_top20$ensembl_id], " (", vst_top20$ensembl_id, ")"),
                          vst_top20$ensembl_id)
write.csv(vst_top20, file.path(out_dir, "vst_top20_degs.csv"), row.names = FALSE)

# 1. Volcano Plot
volc_df <- res_df[!is.na(res_df$padj) & !is.na(res_df$log2FoldChange), ]
volc_df$neg_log10_padj <- pmin(-log10(pmax(volc_df$padj, 1e-300)), 145)
label_df <- volc_df[volc_df$gene_symbol %in% c("SPARCL1", "CACNB2", "DUSP1", "SAMHD1", "ZBTB16", "KCTD12"), ]

p_volcano <- ggplot(volc_df, aes(x = log2FoldChange, y = neg_log10_padj, color = status)) +
  geom_point(alpha = 0.65, size = 1.4) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "#555555", linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#555555", linewidth = 0.5) +
  geom_text(
    data = label_df,
    aes(label = gene_symbol),
    size = 3.1, vjust = -0.8, hjust = 0.5, fontface = "bold",
    check_overlap = TRUE, show.legend = FALSE
  ) +
  scale_color_manual(values = c(
    "Up (padj<0.05, log2FC>=1)" = "#d62828",
    "Down (padj<0.05, log2FC<=-1)" = "#1d3557",
    "Not Significant" = "#adb5bd"
  )) +
  coord_cartesian(ylim = c(0, 145)) +
  labs(
    title = "DESeq2 Volcano Plot: Dexamethasone vs Untreated (airway dataset)",
    subtitle = sprintf("Paired design (~ cell + dex) | Up: %d | Down: %d (padj < 0.05, |log2FC| >= 1)",
                       sum(sig_up), sum(sig_dn)),
    x = expression(bold(log[2] * " Fold Change (trt vs untrt)")),
    y = expression(bold("-" * log[10] * " Adjusted p-value")),
    color = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

ggsave(file.path(out_dir, "volcano_plot.png"), plot = p_volcano, width = 7.8, height = 5.4, dpi = 300)
ggsave(file.path(out_dir, "volcano_plot.pdf"), plot = p_volcano, width = 7.8, height = 5.4)

# 2. PCA QC Plot
p_pca <- ggplot(pca_data, aes(x = PC1, y = PC2, color = dex, shape = cell)) +
  geom_point(size = 4.2, alpha = 0.9) +
  scale_color_manual(values = c("untrt" = "#457b9d", "trt" = "#e63946"),
                     labels = c("untrt" = "Untreated", "trt" = "Dexamethasone")) +
  labs(
    title = "RNA-seq Sample QC: Variance-Stabilized PCA (airway)",
    x = sprintf("PC1: %.1f%% variance", percent_var[1]),
    y = sprintf("PC2: %.1f%% variance", percent_var[2]),
    color = "Condition", shape = "Cell Line"
  ) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

ggsave(file.path(out_dir, "pca_qc_plot.png"), plot = p_pca, width = 6.8, height = 4.8, dpi = 300)

# 3. MA Plot
p_ma <- ggplot(volc_df, aes(x = log10(baseMean + 1), y = log2FoldChange, color = status)) +
  geom_point(alpha = 0.55, size = 1.2) +
  geom_hline(yintercept = 0, color = "#222222", linewidth = 0.6) +
  scale_color_manual(values = c(
    "Up (padj<0.05, log2FC>=1)" = "#d62828",
    "Down (padj<0.05, log2FC<=-1)" = "#1d3557",
    "Not Significant" = "#adb5bd"
  )) +
  coord_cartesian(ylim = c(-6, 6)) +
  labs(
    title = "DESeq2 MA Plot (airway: Dexamethasone vs Untreated)",
    x = expression(bold(log[10] * "(Mean Normalized Count + 1)")),
    y = expression(bold(log[2] * " Fold Change")),
    color = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

ggsave(file.path(out_dir, "ma_plot.png"), plot = p_ma, width = 7.4, height = 4.8, dpi = 300)

# Write metadata summary CSV for Python consumption
meta <- data.frame(
  n_samples = ncol(dds),
  n_genes_raw = n_genes_raw,
  n_genes_tested = n_genes_filtered,
  n_padj_lt_0_05 = sum(!is.na(res_df$padj) & res_df$padj < 0.05),
  n_up_lfc1 = sum(sig_up),
  n_down_lfc1 = sum(sig_dn),
  pc1_var_pct = percent_var[1],
  pc2_var_pct = percent_var[2]
)
write.csv(meta, file.path(out_dir, "deseq2_run_metadata.csv"), row.names = FALSE)
cat(sprintf("[Project 2 DESeq2] Tested %d genes: %d Up, %d Down (padj<0.05, |log2FC|>=1)\n",
            n_genes_filtered, sum(sig_up), sum(sig_dn)))
