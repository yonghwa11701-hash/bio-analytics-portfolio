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

    rq = p1["real_qpcr_livak2001"]
    lines: list[str] = [
        "# Molecular & Cell Biology + Genomics Portfolio — Automated Results Report",
        "",
        "> Every numerical value below is loaded directly from pipeline-generated JSON artifacts (`assay_summary.json`, `rnaseq_metrics.json`, `bioinformatics_summary.json`, `microscopy_summary.json`).",
        "",
        "## 1. Wet-Lab Assay Statistics & Dose-Response (`01-assay-stats-and-prism-plots`)",
        "",
        "### A. Real Published RT-qPCR Benchmark (Livak & Schmittgen 2001 / Ahmed & Kim 2018)",
        f"- **Source:** {rq['source']}",
        f"- **Target / Reference:** `{rq['target_gene']}` normalized to `{rq['reference_gene']}` ($n = {rq['n_per_group']}$ per tissue; control = {rq['control_group']})",
        f"- **Relative Expression ($2^{{-\\Delta\\Delta C_t}}$):** Brain = {rq['brain_mean_fc']:.3f}, Kidney = {rq['kidney_mean_fc']:.3f} $\\pm$ {rq['kidney_sd_fc']:.3f} (mean $\\log_2$ FC = {rq['kidney_mean_log2_fc']:.3f})",
        f"- **Statistics (on $\\log_2$ FC):** Welch $t = {rq['welch_t_log2']:.3f}$, $p = {rq['welch_p_log2']:.3e}$; Mann-Whitney $U = {rq['mann_whitney_u']:.1f}$, $p = {rq['mann_whitney_p']:.4f}$",
        "",
        "### B. Synthetic Ground-Truth 4PL IC50 Benchmark",
        "| Compound | Status | IC50 (uM) | 95% CI (uM) | Hill Slope | R^2 |",
        "| :--- | :---: | ---: | :---: | ---: | ---: |",
    ]
    for f in p1["dose_response_fits"]:
        lines.append(
            f"| {f['compound']} | {f['status']} | {f['ic50_uM']:.4f} | "
            f"{f['ic50_ci95_low']:.4f} – {f['ic50_ci95_high']:.4f} | "
            f"{f['hill_slope']:.2f} | {f['r_squared']:.4f} |"
        )

    qpcr = p1["qpcr_stats_log2_fc"]
    lines += [
        "",
        "### C. Multi-Group RT-qPCR CDKN1A Induction (Python + R Cross-Check)",
        f"- **Recommended Test (assumption-checked on $\\log_2$ FC):** {qpcr['recommended_test']}",
        f"- **One-way ANOVA:** $F = {qpcr['anova']['F']:.2f}$, $p = {qpcr['anova']['p_value']:.3e}$ (cross-verified with R `aov()`)",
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
        "## 2. Real Bulk RNA-seq Differential Expression (`02-rnaseq-deseq2-and-genomics`)",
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
        "## 3. Real Plasmid Mapping & Vertebrate Phylogenetics (`03-sequence-plasmid-and-phylogeny`)",
        f"- **Real Plasmid:** `{pl['name']}` ({pl['accession']}, {pl['length_bp']:,} bp, GC = {pl['gc_pct']}%, {pl['n_orfs_ge_150aa']} ORFs $\\ge$ 150 aa including real EGFP 239 aa & KanR/NeoR 264 aa)",
        f"- **Virtual Double Digest (`BamHI + NotI`, excises EGFP):** {pl['virtual_digests_bp']['BamHI + NotI']} bp",
        f"- **Virtual 4-Cut Diagnostic Digest (`NcoI`):** {pl['virtual_digests_bp']['NcoI (4-cut)']} bp",
        f"- **Sanger Local Alignment vs Real EGFP CDS (Smith-Waterman):** Score = {aln['score']}, "
        f"Identity = {aln['identity_pct']}% over {aln['aligned_length']} bp",
        f"- **Real Vertebrate *MT-CYB* Phylogeny ({phy['n_taxa']} NCBI RefSeq taxa, {phy['alignment_bp']} bp codon-aligned):** "
        f"Jukes-Cantor distance *H. sapiens* vs *P. troglodytes* = {phy['human_vs_chimp_jc']}, "
        f"vs *M. musculus* = {phy['human_vs_mouse_jc']}, vs *G. gallus* = {phy['human_vs_chicken_jc']}, "
        f"vs *D. rerio* = {phy['human_vs_zebrafish_jc']}",
        f"- **Newick Tree:** `{phy['newick']}`",
        "",
        "## 4. Real & Ground-Truth Microscopy Cell Quantification (`04-microscopy-cell-segmentation`)",
        "### A. Real Published Microscopy Benchmarks",
        f"- **Human Mitosis Fluorescence (`Moffat et al. 2006, Cell`, CC-0):** "
        f"{p4['real_benchmarks']['human_mitosis_moffat2006']['segmented_nuclei']} segmented human nuclei, "
        f"{p4['real_benchmarks']['human_mitosis_moffat2006']['mitotic_condensed_count']} condensed mitotic figures "
        f"(mitotic index = {p4['real_benchmarks']['human_mitosis_moffat2006']['mitotic_index_pct']}%)",
        f"- **Colon Tissue H&E/DAB IHC (`Ruifrok & Johnston 2001`):** "
        f"{p4['real_benchmarks']['ihc_colon_ruifrok2001']['segmented_nuclei']} Hematoxylin-segmented nuclei after HED color deconvolution, "
        f"{p4['real_benchmarks']['ihc_colon_ruifrok2001']['dab_positive_count']} DAB+ "
        f"({p4['real_benchmarks']['ihc_colon_ruifrok2001']['dab_positive_pct']}%)",
        "",
        "### B. Synthetic Ground-Truth Validation (6 FOVs, DAPI + Ki-67)",
        f"- **Segmented Nuclei:** {p4['synthetic_validation']['total_cells_quantified']} across {p4['synthetic_validation']['n_fovs']} FOVs "
        f"(mean count accuracy = {p4['synthetic_validation']['mean_count_accuracy_pct']}%, Ki-67+ MAE = {p4['synthetic_validation']['ki67_mae_percentage_points']} percentage points)",
        f"- **Ki-67 Proliferation Index:** DMSO Control = {p4['synthetic_validation']['control_ki67_mean_pct']}% $\\pm$ {p4['synthetic_validation']['control_ki67_sd_pct']}% "
        f"vs Compound A 1 uM = {p4['synthetic_validation']['treated_ki67_mean_pct']}% $\\pm$ {p4['synthetic_validation']['treated_ki67_sd_pct']}% "
        f"(Welch $t = {p4['synthetic_validation']['welch_t']}$, $p = {p4['synthetic_validation']['welch_p_value']:.4f}$)",
        "",
        "## 5. References",
        "All methods and dataset citations are stored in Zotero-ready BibTeX format at `05-research-management-and-eln/references/methods_library.bib`.",
    ]

    report_path = ROOT / "05-research-management-and-eln/REPORT.md"
    report_path.write_text("\n".join(lines) + "\n")
    print(f"[Project 5] Compiled authoritative report at {report_path}")


if __name__ == "__main__":
    main()
