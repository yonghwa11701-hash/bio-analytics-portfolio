"""Project 5: Compile an authoritative, zero-hand-typed Markdown report from pipeline JSON outputs."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def main() -> None:
    p1 = json.loads((ROOT / "01-assay-stats-and-prism-plots/outputs/assay_summary.json").read_text())
    p2 = json.loads((ROOT / "02-rnaseq-deseq2-and-genomics/outputs/rnaseq_metrics.json").read_text())
    p3 = json.loads((ROOT / "03-sequence-plasmid-and-phylogeny/outputs/bioinformatics_summary.json").read_text())
    p4 = json.loads((ROOT / "04-microscopy-cell-segmentation/outputs/microscopy_summary.json").read_text())

    lines: list[str] = [
        "# Molecular & Cell Biology + Genomics Portfolio — Automated Results Report",
        "",
        "> Every numerical value below is loaded directly from pipeline-generated JSON artifacts (`assay_summary.json`, `rnaseq_metrics.json`, `bioinformatics_summary.json`, `microscopy_summary.json`).",
        "",
        "## 1. Wet-Lab Assay Statistics & Dose-Response (`01-assay-stats-and-prism-plots`)",
        "",
        "### 4-Parameter Logistic (4PL) IC50 Summary",
        "| Compound | IC50 (uM) | 95% CI (uM) | Hill Slope | R^2 |",
        "| :--- | ---: | :---: | ---: | ---: |",
    ]
    for f in p1["dose_response_fits"]:
        lines.append(
            f"| {f['compound']} | {f['ic50_uM']:.4f} | "
            f"{f['ic50_ci95_low']:.4f} – {f['ic50_ci95_high']:.4f} | "
            f"{f['hill_slope']:.2f} | {f['r_squared']:.4f} |"
        )

    qpcr = p1["qpcr_stats_log2_fc"]
    lines += [
        "",
        "### RT-qPCR CDKN1A Relative Expression (Livak $2^{-\\Delta\\Delta C_t}$)",
        f"- **Recommended Test (assumption-checked on $\\log_2$ FC):** {qpcr['recommended_test']}",
        f"- **One-way ANOVA:** $F = {qpcr['anova']['F']:.2f}$, $p = {qpcr['anova']['p_value']:.3e}$",
        f"- **Kruskal-Wallis (non-parametric check):** $H = {qpcr['kruskal_wallis']['H']:.2f}$, $p = {qpcr['kruskal_wallis']['p_value']:.3e}$",
        "",
        "| Treatment vs Vehicle | Dunnett Statistic | p-value | Significance |",
        "| :--- | ---: | ---: | :---: |",
    ]
    for row in qpcr["dunnett_vs_control"]:
        p_str = "< 1e-15" if row["p_value"] < 1e-15 else f"{row['p_value']:.3e}"
        lines.append(
            f"| {row['treatment']} | {row['statistic']:.2f} | {p_str} | {row['stars']} |"
        )

    m2 = p2["metadata"]
    lines += [
        "",
        "## 2. Bulk RNA-seq Differential Expression (`02-rnaseq-deseq2-and-genomics`)",
        f"- **Dataset:** {p2['dataset']}",
        f"- **Model Design:** `{p2['design']}` across {int(m2['n_samples'])} samples",
        f"- **Genes:** {int(m2['n_genes_raw']):,} raw → {int(m2['n_genes_tested']):,} tested after low-count filtering",
        f"- **Significant DEGs (`padj < 0.05`):** {int(m2['n_padj_lt_0_05']):,} total "
        f"({int(m2['n_up_lfc1']):,} upregulated and {int(m2['n_down_lfc1']):,} downregulated at $|\\log_2\\text{{FC}}| \\ge 1$)",
        f"- **PCA Variance Explained:** PC1 = {m2['pc1_var_pct']}%, PC2 = {m2['pc2_var_pct']}%",
        "",
        "### Top 5 Differentially Expressed Genes",
        "| Ensembl ID | Symbol | Base Mean | log2 Fold Change | Adjusted p-value |",
        "| :--- | :--- | ---: | ---: | ---: |",
    ]
    for g in p2["top5_degs"]:
        sym = g["gene_symbol"] or "—"
        lines.append(
            f"| `{g['ensembl_id']}` | {sym} | {g['baseMean']:.1f} | {g['log2FoldChange']:.2f} | {g['padj']:.2e} |"
        )

    pl = p3["plasmid"]
    aln = p3["sanger_local_alignment"]
    phy = p3["phylogeny"]
    lines += [
        "",
        "## 3. Sequence Alignment, Plasmid Mapping & Phylogenetics (`03-sequence-plasmid-and-phylogeny`)",
        f"- **Plasmid:** `{pl['name']}` ({pl['length_bp']:,} bp, GC = {pl['gc_pct']}%, {pl['n_orfs_ge_150aa']} ORFs $\\ge$ 150 aa)",
        f"- **Virtual Double Digest (`BamHI + XhoI`):** {pl['virtual_digests_bp']['BamHI + XhoI']} bp",
        f"- **Sanger Local Alignment (Smith-Waterman):** Score = {aln['score']}, "
        f"Identity = {aln['identity_pct']}% over {aln['aligned_length']} bp",
        f"- **Phylogeny ({phy['n_taxa']} vertebrate taxa, {phy['alignment_bp']} bp):** "
        f"Jukes-Cantor distance *Homo sapiens* vs *Pan troglodytes* = {phy['human_vs_chimp_jc']}, "
        f"vs *Danio rerio* = {phy['human_vs_zebrafish_jc']}",
        f"- **Newick Tree:** `{phy['newick']}`",
        "",
        "## 4. Fluorescence Microscopy Cell Quantification (`04-microscopy-cell-segmentation`)",
        f"- **Fields of View (FOVs):** {p4['n_fovs']} ({p4['total_cells_quantified']} total segmented nuclei)",
        f"- **Mean Watershed Count Accuracy vs Ground Truth:** {p4['mean_count_accuracy_pct']}%",
        f"- **Ki-67 Proliferation Index (DMSO Control):** {p4['control_ki67_mean_pct']}% $\\pm$ {p4['control_ki67_sd_pct']}%",
        f"- **Ki-67 Proliferation Index (Compound A 1 uM):** {p4['treated_ki67_mean_pct']}% $\\pm$ {p4['treated_ki67_sd_pct']}%",
        f"- **Welch's t-test:** $t = {p4['welch_t']}$, $p = {p4['welch_p_value']:.4f}$",
        "",
        "## 5. References",
        "All methods citations are stored in Zotero-ready BibTeX format at `05-research-management-and-eln/references/methods_library.bib`.",
    ]

    report_path = ROOT / "05-research-management-and-eln/REPORT.md"
    report_path.write_text("\n".join(lines) + "\n")
    print(f"[Project 5] Compiled authoritative report at {report_path}")


if __name__ == "__main__":
    main()
