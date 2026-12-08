"""End-to-end mathematical and artifact verification tests for bio-analytics-portfolio."""

from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "01-assay-stats-and-prism-plots"))
sys.path.insert(0, str(ROOT / "03-sequence-plasmid-and-phylogeny"))
sys.path.insert(0, str(ROOT / "04-microscopy-cell-segmentation"))

from assay_stats import compute_qpcr_ddct, fit_dose_response, four_param_logistic, run_group_comparison
from bio_tools import (
    find_orfs,
    find_restriction_sites,
    jukes_cantor_distance,
    primer_tm_salt_adjusted,
    reverse_complement,
    simulate_circular_digest,
    smith_waterman,
    upgma_tree,
)
from cell_pipeline import quantify_cells, segment_nuclei_watershed, simulate_fluorescence_fov


def test_four_param_logistic_ic50_recovery():
    concs = np.array([0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0])
    true_ic50 = 0.25
    y = four_param_logistic(concs, bottom=5.0, top=100.0, ic50=true_ic50, hill=1.4)
    fit = fit_dose_response(concs, y, compound="TestDrug", n_boot=50)
    assert abs(fit.ic50_uM - true_ic50) < 1e-3
    assert fit.r_squared > 0.999


def test_qpcr_ddct_exact_fold_change():
    # If target Ct drops by 2 cycles relative to Vehicle (with identical GAPDH), fold change must be 2^2 = 4.0
    df = pd.DataFrame(
        {
            "treatment": ["Vehicle", "Vehicle", "Vehicle", "Treated", "Treated", "Treated"],
            "ct_gapdh": [18.0, 18.0, 18.0, 18.0, 18.0, 18.0],
            "ct_target": [24.0, 24.0, 24.0, 22.0, 22.0, 22.0],
        }
    )
    out = compute_qpcr_ddct(df)
    assert np.allclose(out.loc[out["treatment"] == "Vehicle", "fold_change"], 1.0)
    assert np.allclose(out.loc[out["treatment"] == "Treated", "fold_change"], 4.0)


def test_group_comparison_detects_strong_signal():
    rng = np.random.default_rng(7)
    df = pd.DataFrame(
        {
            "treatment": ["Vehicle"] * 6 + ["Drug"] * 6 + ["Inactive"] * 6,
            "val": np.concatenate(
                [rng.normal(0.0, 0.2, 6), rng.normal(3.0, 0.2, 6), rng.normal(0.05, 0.2, 6)]
            ),
        }
    )
    res = run_group_comparison(df, value_col="val")
    assert res["anova"]["p_value"] < 1e-6
    dunnett = {r["treatment"]: r["p_value"] for r in res["dunnett_vs_control"]}
    assert dunnett["Drug"] < 1e-5
    assert dunnett["Inactive"] > 0.05


def test_bioinformatics_core_algorithms():
    assert reverse_complement("GAATTC") == "GAATTC"
    assert reverse_complement("ATGCCC") == "GGGCAT"
    assert 45.0 < primer_tm_salt_adjusted("ATGGTGAGCAAGGGCGAGGAG") < 75.0

    # Circular digest fragments must always sum to exact plasmid length
    frags = simulate_circular_digest(4850, [820, 1370, 2100])
    assert sum(frags) == 4850
    assert sorted(frags, reverse=True) == frags

    # Smith-Waterman finds exact conserved motif inside noisy flanking sequence
    aln = smith_waterman("TTTTACGTTGCATGCATGGGG", "CCCACGTTGCATGCATAAA")
    assert aln.identity_pct == 100.0
    assert aln.aligned_length == 13

    # ORF finder finds embedded ORF cleanly
    orf_dna = "CCCATG" + "GCT" * 90 + "TAAGGG"
    orfs = find_orfs(orf_dna, min_aa=80)
    assert len(orfs) == 1
    assert orfs[0]["length_aa"] == 91

    # Restriction site finder detects EcoRI
    sites = find_restriction_sites("AAACCCGAATTCTTTGGG")
    assert sites["EcoRI"] == [7]

    # Jukes-Cantor distance & UPGMA tree
    assert jukes_cantor_distance("ACGTACGT", "ACGTACGT") == 0.0
    d = np.array([[0.0, 0.1, 0.5], [0.1, 0.0, 0.5], [0.5, 0.5, 0.0]])
    nwk = upgma_tree(["A", "B", "C"], d).to_newick()
    assert nwk.endswith(";") and "A:" in nwk and "B:" in nwk and "C:" in nwk


def test_microscopy_segmentation_and_quantification():
    dapi, ki67, gt = simulate_fluorescence_fov(n_cells=35, ki67_positive_prob=0.6, seed=99)
    labels = segment_nuclei_watershed(dapi)
    df = quantify_cells(labels, dapi, ki67)
    # Count should be reasonably accurate even with clustered nuclei
    assert abs(len(df) - gt["true_n_cells"]) <= 6
    measured_pct = 100.0 * df["ki67_positive"].mean()
    assert abs(measured_pct - gt["true_ki67_pct"]) < 15.0


def test_generated_pipeline_outputs_exist_and_are_valid():
    required_files = [
        ROOT / "01-assay-stats-and-prism-plots/outputs/assay_summary.json",
        ROOT / "01-assay-stats-and-prism-plots/outputs/wetlab_assay_workbook.xlsx",
        ROOT / "01-assay-stats-and-prism-plots/outputs/dose_response_curves.png",
        ROOT / "01-assay-stats-and-prism-plots/outputs/qpcr_prism_plot.png",
        ROOT / "01-assay-stats-and-prism-plots/outputs/r_qpcr_ggplot.png",
        ROOT / "01-assay-stats-and-prism-plots/outputs/r_tukey_verification.csv",
        ROOT / "02-rnaseq-deseq2-and-genomics/outputs/deseq2_results.csv",
        ROOT / "02-rnaseq-deseq2-and-genomics/outputs/volcano_plot.png",
        ROOT / "02-rnaseq-deseq2-and-genomics/outputs/pca_qc_plot.png",
        ROOT / "02-rnaseq-deseq2-and-genomics/outputs/top20_deg_heatmap.png",
        ROOT / "02-rnaseq-deseq2-and-genomics/outputs/rnaseq_metrics.json",
        ROOT / "03-sequence-plasmid-and-phylogeny/outputs/plasmid_map_and_gel.png",
        ROOT / "03-sequence-plasmid-and-phylogeny/outputs/phylogenetic_tree.png",
        ROOT / "03-sequence-plasmid-and-phylogeny/outputs/vertebrate_phylogeny.nwk",
        ROOT / "03-sequence-plasmid-and-phylogeny/outputs/bioinformatics_summary.json",
        ROOT / "04-microscopy-cell-segmentation/outputs/segmentation_qc_panel.png",
        ROOT / "04-microscopy-cell-segmentation/outputs/single_cell_features.csv",
        ROOT / "04-microscopy-cell-segmentation/outputs/microscopy_summary.json",
        ROOT / "05-research-management-and-eln/REPORT.md",
    ]
    for path in required_files:
        assert path.exists() and path.stat().st_size > 0, f"Missing or empty output: {path}"

    # Verify real DESeq2 airway results detected strong glucocorticoid induction
    rnaseq = json.loads((ROOT / "02-rnaseq-deseq2-and-genomics/outputs/rnaseq_metrics.json").read_text())
    assert rnaseq["metadata"]["n_genes_tested"] > 10000
    assert rnaseq["metadata"]["n_up_lfc1"] > 100

    # Cross-check Python ANOVA F-statistic against independent R aov() output
    assay_sum = json.loads((ROOT / "01-assay-stats-and-prism-plots/outputs/assay_summary.json").read_text())
    r_tukey = pd.read_csv(ROOT / "01-assay-stats-and-prism-plots/outputs/r_tukey_verification.csv")
    py_f = assay_sum["qpcr_stats_log2_fc"]["anova"]["F"]
    r_f = float(r_tukey["anova_F"].iloc[0])
    assert abs(py_f - r_f) < 1e-4, f"Python F ({py_f}) != R F ({r_f})"

    # Verify Bioconductor rowData HGNC symbols populated for top DEGs
    vst20 = pd.read_csv(ROOT / "02-rnaseq-deseq2-and-genomics/outputs/vst_top20_degs.csv")
    assert vst20["label"].str.contains(r"\(ENSG").sum() >= 18
