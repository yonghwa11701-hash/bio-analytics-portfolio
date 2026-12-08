"""End-to-end mathematical, edge-case regression, and artifact verification tests for bio-analytics-portfolio."""

from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest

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
    fit = fit_dose_response(concs, y, compound="TestDrug")
    assert fit.status == "ok"
    assert fit.ic50_uM is not None and abs(fit.ic50_uM - true_ic50) < 1e-3
    assert fit.r_squared is not None and fit.r_squared > 0.999


def test_dose_response_handles_inactive_and_nans_without_crashing():
    # Regression test: flat inactive curve previously raised ValueError (initial guess outside bounds)
    concs = np.array([0.01, 0.1, 1.0, 10.0, 100.0])
    flat_y = np.array([100.0, 99.0, 101.0, 98.0, 99.5])
    inactive = fit_dose_response(concs, flat_y, compound="Inactive")
    assert inactive.status == "inactive"
    assert inactive.ic50_uM is None

    # Regression test: NaN entries and insufficient points must not produce inf CIs
    short_fit = fit_dose_response(
        np.array([0.01, 0.1, 1.0, 10.0, np.nan]),
        np.array([100.0, 80.0, 50.0, 10.0, 5.0]),
        compound="TooShort",
    )
    assert short_fit.status == "fit_failed"
    assert short_fit.ic50_ci95_high is None


def test_qpcr_ddct_exact_fold_change_and_missing_control_error():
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

    # Regression test: missing control group must raise ValueError instead of silent NaNs
    with pytest.raises(ValueError, match="Control group"):
        compute_qpcr_ddct(df, control_group="NonExistentControl")


def test_group_comparison_detects_signal_and_handles_small_n():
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

    # Regression test: n=2 per group cannot run Shapiro-Wilk -> must NOT claim all_normal=True
    df_small = pd.DataFrame({"treatment": ["Vehicle", "Vehicle", "Drug", "Drug"], "val": [0.0, 0.1, 2.0, 2.1]})
    res_small = run_group_comparison(df_small, value_col="val")
    assert res_small["assumptions"]["all_normal_alpha_0.05"] is False
    assert "Kruskal-Wallis" in res_small["recommended_test"]


def test_bioinformatics_core_algorithms():
    assert reverse_complement("GAATTC") == "GAATTC"
    assert reverse_complement("ATGCCC") == "GGGCAT"
    assert 45.0 < primer_tm_salt_adjusted("ATGGTGAGCAAGGGCGAGGAG") < 75.0

    frags = simulate_circular_digest(4850, [820, 1370, 2100])
    assert sum(frags) == 4850
    assert sorted(frags, reverse=True) == frags

    aln = smith_waterman("TTTTACGTTGCATGCATGGGG", "CCCACGTTGCATGCATAAA")
    assert aln.identity_pct == 100.0
    assert aln.aligned_length == 13

    orf_dna = "CCCATG" + "GCT" * 90 + "TAAGGG"
    orfs = find_orfs(orf_dna, min_aa=80)
    assert len(orfs) == 1
    assert orfs[0]["length_aa"] == 91

    sites = find_restriction_sites("AAACCCGAATTCTTTGGG")
    assert sites["EcoRI"] == [7]


def test_bioinformatics_edge_case_regressions():
    # Regression: non-palindromic Type IIS enzyme (BsaI) must be detected on BOTH strands
    bsai = {"BsaI": ("GGTCTC", 7)}
    assert find_restriction_sites("AAACCCGGTCTCGGGTTT", bsai)["BsaI"] == [13]
    assert find_restriction_sites("AAACCCGAGACCGGGTTT", bsai)["BsaI"] == [5]

    # Regression: circular origin-wrapping restriction site
    wrap_seq = "TTC" + "A" * 100 + "GAA"
    assert find_restriction_sites(wrap_seq, {"EcoRI": ("GAATTC", 1)})["EcoRI"] == [104]

    # Regression: empty Smith-Waterman alignment returns 0-0 coordinates
    empty_aln = smith_waterman("", "ACGT")
    assert empty_aln.score == 0 and empty_aln.query_start == 0 and empty_aln.query_end == 0

    # Regression: Jukes-Cantor rejects unequal lengths and avoids -0.0
    with pytest.raises(ValueError, match="equal length"):
        jukes_cantor_distance("AAAA", "AAAAAAAA")
    jc0 = jukes_cantor_distance("ACGTACGT", "ACGTACGT")
    assert jc0 == 0.0 and not np.signbit(jc0)

    # Regression: 1-taxon Newick includes trailing semicolon; empty/invalid matrices raise ValueError
    assert upgma_tree(["A"], np.zeros((1, 1))).to_newick() == "A:0.00000;"
    with pytest.raises(ValueError):
        upgma_tree([], np.zeros((0, 0)))
    with pytest.raises(ValueError):
        upgma_tree(["A", "B"], np.array([[0.0, 0.2], [0.5, 0.0]]))


def test_microscopy_segmentation_and_quantification():
    dapi, ki67, gt = simulate_fluorescence_fov(n_cells=35, ki67_positive_prob=0.6, seed=99)
    labels = segment_nuclei_watershed(dapi)
    df = quantify_cells(labels, dapi, ki67)
    assert abs(len(df) - gt["true_n_cells"]) <= 6
    measured_pct = 100.0 * df["ki67_positive"].mean()
    assert abs(measured_pct - gt["true_ki67_pct"]) < 15.0


def test_microscopy_empty_and_noise_only_images_yield_zero_false_positives():
    # Regression: uniform blank image returns empty DataFrame with full schema
    blank = np.full((256, 256), 500, dtype=np.uint16)
    lbl_blank = segment_nuclei_watershed(blank)
    assert lbl_blank.max() == 0
    df_blank = quantify_cells(lbl_blank, blank, blank)
    assert len(df_blank) == 0
    assert "ki67_positive" in df_blank.columns and "area_px" in df_blank.columns

    # Regression: pure Gaussian sensor noise previously produced 26 false-positive nuclei under bare Otsu
    rng = np.random.default_rng(0)
    noisy = rng.normal(3000, 150, (256, 256)).clip(0, 65535).astype(np.uint16)
    lbl_noisy = segment_nuclei_watershed(noisy)
    assert lbl_noisy.max() == 0


def test_generated_pipeline_outputs_exist_and_are_valid():
    required_files = [
        ROOT / "01-assay-stats-and-prism-plots/outputs/assay_summary.json",
        ROOT / "01-assay-stats-and-prism-plots/outputs/wetlab_assay_workbook.xlsx",
        ROOT / "01-assay-stats-and-prism-plots/outputs/dose_response_curves.png",
        ROOT / "01-assay-stats-and-prism-plots/outputs/qpcr_prism_plot.png",
        ROOT / "01-assay-stats-and-prism-plots/outputs/r_qpcr_ggplot.png",
        ROOT / "01-assay-stats-and-prism-plots/outputs/r_tukey_verification.csv",
        ROOT / "01-assay-stats-and-prism-plots/outputs/real_qpcr_cmyc_livak2001.png",
        ROOT / "01-assay-stats-and-prism-plots/outputs/real_qpcr_cmyc_results.csv",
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
        ROOT / "04-microscopy-cell-segmentation/outputs/real_microscopy_benchmarks.png",
        ROOT / "04-microscopy-cell-segmentation/outputs/real_mitosis_cells.csv",
        ROOT / "04-microscopy-cell-segmentation/outputs/real_ihc_cells.csv",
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

    # Cross-check Python ANOVA F-statistic against independent R aov() output & verify real Livak 2001 qPCR
    assay_sum = json.loads((ROOT / "01-assay-stats-and-prism-plots/outputs/assay_summary.json").read_text())
    r_tukey = pd.read_csv(ROOT / "01-assay-stats-and-prism-plots/outputs/r_tukey_verification.csv")
    py_f = assay_sum["qpcr_stats_log2_fc"]["anova"]["F"]
    r_f = float(r_tukey["anova_F"].iloc[0])
    assert abs(py_f - r_f) < 1e-4, f"Python F ({py_f}) != R F ({r_f})"
    assert 5.0 < assay_sum["real_qpcr_livak2001"]["kidney_mean_fc"] < 6.5
    assert assay_sum["real_qpcr_livak2001"]["welch_p_log2"] < 1e-6

    # Verify Bioconductor rowData HGNC symbols populated for top DEGs
    vst20 = pd.read_csv(ROOT / "02-rnaseq-deseq2-and-genomics/outputs/vst_top20_degs.csv")
    assert vst20["label"].str.contains(r"\(ENSG").sum() >= 18

    # Verify real pEGFP-N1 (4,733 bp) and evolutionary ordering of real NCBI vertebrate MT-CYB distances
    bio = json.loads((ROOT / "03-sequence-plasmid-and-phylogeny/outputs/bioinformatics_summary.json").read_text())
    assert bio["plasmid"]["length_bp"] == 4733
    assert bio["plasmid"]["virtual_digests_bp"]["BamHI + NotI"] == [3992, 741]
    phy = bio["phylogeny"]
    assert phy["human_vs_chimp_jc"] < phy["human_vs_mouse_jc"] < phy["human_vs_chicken_jc"] < phy["human_vs_zebrafish_jc"]

    # Verify real published microscopy benchmarks (both fluorescence mitosis and cytoplasmic DAB+ IHC)
    mic = json.loads((ROOT / "04-microscopy-cell-segmentation/outputs/microscopy_summary.json").read_text())
    assert mic["real_benchmarks"]["human_mitosis_moffat2006"]["segmented_nuclei"] >= 150
    assert mic["real_benchmarks"]["ihc_colon_ruifrok2001"]["segmented_nuclei"] >= 80
    assert 10.0 < mic["real_benchmarks"]["ihc_colon_ruifrok2001"]["dab_positive_pct"] < 90.0
