"""Project 4: Real published microscopy benchmarks (Moffat 2006 Cell fluorescence + Ruifrok 2001 IHC) & synthetic Ki-67 ground-truth validation."""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from scipy import stats
from skimage import color, data, measure, segmentation

from cell_pipeline import quantify_cells, segment_nuclei_watershed, simulate_fluorescence_fov

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"
OUT_DIR = BASE_DIR / "outputs"


def _to_u8(img16: np.ndarray) -> np.ndarray:
    p99 = np.percentile(img16, 99.5)
    scaled = np.clip(img16.astype(np.float64) / max(p99, 1.0), 0.0, 1.0)
    return (scaled * 255).astype(np.uint8)


def run_real_microscopy_benchmarks() -> dict:
    """Run segmentation & quantification on 2 real published microscopy datasets:
    1) Moffat et al. (2006) Cell — real human fluorescence nuclei (mitosis.tif, CC-0)
    2) Ruifrok & Johnston (2001) — real human colon H&E/DAB IHC tissue (HED color deconvolution)
    """
    # --- 1. Real Fluorescence Microscopy: Human cells undergoing mitosis (Moffat et al. 2006, Cell) ---
    mit_raw = np.array(Image.open(DATA_DIR / "real_human_mitosis_moffat.tif"))
    mit_labels = segment_nuclei_watershed(mit_raw, min_area_px=35, min_distance=7, min_snr=3.0)
    props_mit = measure.regionprops(mit_labels, intensity_image=mit_raw)

    mean_ints = np.array([p.intensity_mean for p in props_mit], dtype=float)
    # Condensed mitotic chromatin exhibits markedly elevated nuclear DNA intensity (> median + 2.5*MAD)
    med_i = float(np.median(mean_ints))
    mad_i = float(np.median(np.abs(mean_ints - med_i))) * 1.4826
    mitotic_thresh = med_i + 2.5 * max(mad_i, 1.0)

    mit_rows = []
    for p in props_mit:
        perim = max(float(p.perimeter), 1e-6)
        circ = min(4.0 * math.pi * float(p.area) / (perim ** 2), 1.0)
        mit_rows.append(
            {
                "cell_id": int(p.label),
                "area_px": int(p.area),
                "circularity": round(circ, 3),
                "eccentricity": round(float(p.eccentricity), 3),
                "mean_intensity": round(float(p.intensity_mean), 2),
                "max_intensity": round(float(p.intensity_max), 2),
                "mitotic_condensed": bool(p.intensity_mean > mitotic_thresh),
            }
        )
    df_mit = pd.DataFrame(mit_rows)
    df_mit.to_csv(OUT_DIR / "real_mitosis_cells.csv", index=False)

    # --- 2. Real Tissue IHC Microscopy: Ruifrok & Johnston (2001) H&E/DAB Color Deconvolution ---
    ihc_rgb = data.immunohistochemistry()
    hed = color.rgb2hed(ihc_rgb)
    h_stain = hed[:, :, 0]
    dab_stain = hed[:, :, 2]

    h_norm = np.clip((h_stain - h_stain.min()) / max(h_stain.max() - h_stain.min(), 1e-9), 0.0, 1.0)
    h_u16 = (h_norm * 65535.0).astype(np.uint16)
    ihc_labels = segment_nuclei_watershed(h_u16, min_area_px=30, min_distance=6, min_snr=2.0)

    # QuPath-style cytoplasmic expansion (6 px ring around each nucleus) + Otsu DAB optical-density threshold
    from skimage import filters
    cell_regions = segmentation.expand_labels(ihc_labels, distance=6)
    dab_cutoff = float(filters.threshold_otsu(dab_stain))

    props_h = measure.regionprops(ihc_labels, intensity_image=h_stain)
    props_d = {p.label: p for p in measure.regionprops(cell_regions, intensity_image=dab_stain)}
    ihc_rows = []
    for p in props_h:
        dp = props_d[p.label]
        d_mean = float(dp.intensity_mean)
        ihc_rows.append(
            {
                "cell_id": int(p.label),
                "area_px": int(p.area),
                "hematoxylin_mean": round(float(p.intensity_mean), 4),
                "dab_cell_mean": round(d_mean, 4),
                "dab_positive": bool(d_mean > dab_cutoff),
            }
        )
    df_ihc = pd.DataFrame(ihc_rows)
    df_ihc.to_csv(OUT_DIR / "real_ihc_cells.csv", index=False)

    # --- Render 6-panel Real Microscopy Benchmark Figure ---
    fig, axes = plt.subplots(2, 3, figsize=(13.2, 8.4), dpi=300)

    # Row 1: Real Human Mitosis Fluorescence
    mit_disp = _to_u8(mit_raw)
    axes[0, 0].imshow(mit_disp, cmap="magma")
    axes[0, 0].set_title("Real Fluorescence: Human Nuclei (Moffat 2006 Cell)", fontsize=9.8, fontweight="bold")
    axes[0, 0].axis("off")

    mit_bnd = segmentation.find_boundaries(mit_labels, mode="outer")
    mit_rgb = np.stack([mit_disp, mit_disp, mit_disp], axis=-1)
    mit_rgb[mit_bnd] = [0, 230, 255]
    axes[0, 1].imshow(mit_rgb)
    axes[0, 1].set_title(f"Watershed Segmentation (n = {len(df_mit)} real nuclei)", fontsize=9.8, fontweight="bold")
    axes[0, 1].axis("off")

    mit_ids = set(df_mit.loc[df_mit["mitotic_condensed"], "cell_id"].tolist())
    mit_cls = np.zeros((*mit_labels.shape, 3), dtype=np.uint8)
    for cid in df_mit["cell_id"]:
        mit_cls[mit_labels == cid] = [255, 195, 0] if cid in mit_ids else [65, 105, 225]
    mit_idx_pct = 100.0 * len(mit_ids) / max(len(df_mit), 1)
    axes[0, 2].imshow(mit_cls)
    axes[0, 2].set_title(f"Mitotic Condensed Nuclei (Gold): {len(mit_ids)} ({mit_idx_pct:.1f}%)", fontsize=9.8, fontweight="bold")
    axes[0, 2].axis("off")

    # Row 2: Real Colon Tissue IHC (H&E + DAB)
    axes[1, 0].imshow(ihc_rgb)
    axes[1, 0].set_title("Real IHC Tissue: Colon H&E + DAB (Ruifrok 2001)", fontsize=9.8, fontweight="bold")
    axes[1, 0].axis("off")

    h_disp = _to_u8(h_u16)
    ihc_bnd = segmentation.find_boundaries(ihc_labels, mode="outer")
    ihc_ov = ihc_rgb.copy()
    ihc_ov[ihc_bnd] = [0, 255, 128]
    axes[1, 1].imshow(ihc_ov)
    axes[1, 1].set_title(f"HED Deconvolution + Watershed (n = {len(df_ihc)} nuclei)", fontsize=9.8, fontweight="bold")
    axes[1, 1].axis("off")

    dab_ids = set(df_ihc.loc[df_ihc["dab_positive"], "cell_id"].tolist())
    ihc_cls = np.zeros((*ihc_labels.shape, 3), dtype=np.uint8)
    for cid in df_ihc["cell_id"]:
        ihc_cls[ihc_labels == cid] = [190, 95, 35] if cid in dab_ids else [70, 130, 180]
    dab_pct = 100.0 * len(dab_ids) / max(len(df_ihc), 1)
    axes[1, 2].imshow(ihc_cls)
    axes[1, 2].set_title(f"DAB+ (Brown): {len(dab_ids)}/{len(df_ihc)} ({dab_pct:.1f}%)", fontsize=9.8, fontweight="bold")
    axes[1, 2].axis("off")

    fig.suptitle("Real Published Microscopy Benchmarks: Fluorescence Mitosis & IHC Digital Pathology", fontsize=12.5, fontweight="bold")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "real_microscopy_benchmarks.png", dpi=300)
    plt.close(fig)

    return {
        "human_mitosis_moffat2006": {
            "source": "Moffat et al. (2006) Cell 124(6):1283-1298 (CC-0, mitosis.tif)",
            "segmented_nuclei": int(len(df_mit)),
            "mitotic_condensed_count": int(len(mit_ids)),
            "mitotic_index_pct": round(mit_idx_pct, 2),
            "median_area_px": round(float(df_mit["area_px"].median()), 1),
            "mean_circularity": round(float(df_mit["circularity"].mean()), 3),
        },
        "ihc_colon_ruifrok2001": {
            "source": "Ruifrok & Johnston (2001) Anal. Quant. Cytol. Histol. 23:291-299 (scikit-image IHC)",
            "segmented_nuclei": int(len(df_ihc)),
            "dab_positive_count": int(len(dab_ids)),
            "dab_positive_pct": round(dab_pct, 2),
            "median_area_px": round(float(df_ihc["area_px"].median()), 1),
        },
    }


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Real published microscopy benchmarks (Fluorescence + IHC)
    real_benchmarks = run_real_microscopy_benchmarks()

    # 2. Synthetic ground-truth validation (6 FOVs: DMSO Control vs Compound A 1 uM)
    fov_specs = [
        ("DMSO_Control", "FOV_1", 56, 0.72, 101),
        ("DMSO_Control", "FOV_2", 52, 0.69, 102),
        ("DMSO_Control", "FOV_3", 58, 0.74, 103),
        ("Compound_A_1uM", "FOV_1", 48, 0.24, 201),
        ("Compound_A_1uM", "FOV_2", 50, 0.20, 202),
        ("Compound_A_1uM", "FOV_3", 46, 0.22, 203),
    ]

    all_cells = []
    fov_rows = []
    showcase: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, pd.DataFrame]] = {}

    for cond, fov_id, n_cells, ki67_prob, seed in fov_specs:
        dapi, ki67, gt = simulate_fluorescence_fov(
            n_cells=n_cells, ki67_positive_prob=ki67_prob, seed=seed
        )
        Image.fromarray(_to_u8(dapi)).save(DATA_DIR / f"{cond}_{fov_id}_DAPI.png")
        Image.fromarray(_to_u8(ki67)).save(DATA_DIR / f"{cond}_{fov_id}_Ki67.png")

        labels = segment_nuclei_watershed(dapi)
        df_cells = quantify_cells(labels, dapi, ki67)
        df_cells.insert(0, "fov_id", fov_id)
        df_cells.insert(0, "condition", cond)
        all_cells.append(df_cells)

        n_det = int(len(df_cells))
        n_pos = int(df_cells["ki67_positive"].sum())
        ki67_pct = round(100.0 * n_pos / max(n_det, 1), 2)
        fov_rows.append(
            {
                "condition": cond,
                "fov_id": fov_id,
                "true_n_cells": gt["true_n_cells"],
                "detected_n_cells": n_det,
                "count_accuracy_pct": round(100.0 * (1.0 - abs(n_det - gt["true_n_cells"]) / gt["true_n_cells"]), 1),
                "true_ki67_pct": gt["true_ki67_pct"],
                "measured_ki67_pct": ki67_pct,
                "mean_nuclear_area_px": round(float(df_cells["area_px"].mean()), 1),
                "mean_circularity": round(float(df_cells["circularity"].mean()), 3),
            }
        )

        if fov_id == "FOV_1":
            showcase[cond] = (dapi, ki67, labels, df_cells)

    df_all = pd.concat(all_cells, ignore_index=True)
    df_fov = pd.DataFrame(fov_rows)
    df_all.to_csv(OUT_DIR / "single_cell_features.csv", index=False)
    df_fov.to_csv(OUT_DIR / "fov_summary.csv", index=False)

    ctrl_vals = df_fov.loc[df_fov["condition"] == "DMSO_Control", "measured_ki67_pct"].to_numpy()
    trt_vals = df_fov.loc[df_fov["condition"] == "Compound_A_1uM", "measured_ki67_pct"].to_numpy()
    t_stat, t_p = stats.ttest_ind(ctrl_vals, trt_vals, equal_var=False)

    fig, axes = plt.subplots(2, 3, figsize=(13.2, 8.2), dpi=300)
    for row_idx, cond in enumerate(["DMSO_Control", "Compound_A_1uM"]):
        dapi, ki67, labels, df_c = showcase[cond]
        d_u8 = _to_u8(dapi)
        k_u8 = _to_u8(ki67)

        rgb = np.zeros((*d_u8.shape, 3), dtype=np.uint8)
        rgb[..., 2] = d_u8
        rgb[..., 1] = k_u8

        boundaries = segmentation.find_boundaries(labels, mode="outer")
        overlay = rgb.copy()
        overlay[boundaries] = [255, 220, 40]

        axes[row_idx, 0].imshow(d_u8, cmap="Blues_r")
        axes[row_idx, 0].set_title(f"{cond} — Raw DAPI (FOV 1)", fontsize=10, fontweight="bold")
        axes[row_idx, 0].axis("off")

        axes[row_idx, 1].imshow(overlay)
        axes[row_idx, 1].set_title(
            f"{cond} — Composite + Watershed (n={len(df_c)})", fontsize=10, fontweight="bold"
        )
        axes[row_idx, 1].axis("off")

        pos_ids = set(df_c.loc[df_c["ki67_positive"], "cell_id"].tolist())
        cls_rgb = np.zeros((*labels.shape, 3), dtype=np.uint8)
        for cid in df_c["cell_id"]:
            mask = labels == cid
            cls_rgb[mask] = [46, 204, 113] if cid in pos_ids else [52, 152, 219]
        axes[row_idx, 2].imshow(cls_rgb)
        pct_pos = 100.0 * len(pos_ids) / max(len(df_c), 1)
        axes[row_idx, 2].set_title(
            f"{cond} — Ki-67+ (Green): {pct_pos:.1f}%", fontsize=10, fontweight="bold"
        )
        axes[row_idx, 2].axis("off")

    fig.suptitle(
        f"Synthetic Ground-Truth Validation: Nuclear Segmentation & Ki-67 Quantification "
        f"(Control {ctrl_vals.mean():.1f}% vs Treated {trt_vals.mean():.1f}%, Welch p = {t_p:.4f})",
        fontsize=12.2,
        fontweight="bold",
    )
    fig.tight_layout()
    fig.savefig(OUT_DIR / "segmentation_qc_panel.png", dpi=300)
    plt.close(fig)

    summary = {
        "real_benchmarks": real_benchmarks,
        "synthetic_validation": {
            "n_fovs": int(len(df_fov)),
            "total_cells_quantified": int(len(df_all)),
            "mean_count_accuracy_pct": round(float(df_fov["count_accuracy_pct"].mean()), 2),
            "ki67_mae_percentage_points": round(float(np.mean(np.abs(df_fov["measured_ki67_pct"] - df_fov["true_ki67_pct"]))), 2),
            "control_ki67_mean_pct": round(float(ctrl_vals.mean()), 2),
            "control_ki67_sd_pct": round(float(ctrl_vals.std(ddof=1)), 2),
            "treated_ki67_mean_pct": round(float(trt_vals.mean()), 2),
            "treated_ki67_sd_pct": round(float(trt_vals.std(ddof=1)), 2),
            "welch_t": round(float(t_stat), 3),
            "welch_p_value": float(t_p),
        },
    }
    (OUT_DIR / "microscopy_summary.json").write_text(json.dumps(summary, indent=2))
    print(
        f"[Project 4] Real benchmarks: {real_benchmarks['human_mitosis_moffat2006']['segmented_nuclei']} mitosis nuclei, "
        f"{real_benchmarks['ihc_colon_ruifrok2001']['segmented_nuclei']} IHC nuclei | Synthetic: {len(df_all)} cells"
    )


if __name__ == "__main__":
    main()
