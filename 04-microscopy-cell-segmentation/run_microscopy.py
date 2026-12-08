"""Project 4: Run multi-FOV fluorescence microscopy segmentation, Ki-67 proliferation quantification, and visual QC."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from scipy import stats
from skimage import segmentation

from cell_pipeline import quantify_cells, segment_nuclei_watershed, simulate_fluorescence_fov

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"
OUT_DIR = BASE_DIR / "outputs"


def _to_u8(img16: np.ndarray) -> np.ndarray:
    p99 = np.percentile(img16, 99.5)
    scaled = np.clip(img16.astype(np.float64) / max(p99, 1.0), 0.0, 1.0)
    return (scaled * 255).astype(np.uint8)


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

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
        # Save raw 8-bit preview PNGs for ImageJ/FIJI inspection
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

    # Render 6-panel microscopy QC & quantification figure
    fig, axes = plt.subplots(2, 3, figsize=(13.2, 8.2), dpi=300)

    for row_idx, cond in enumerate(["DMSO_Control", "Compound_A_1uM"]):
        dapi, ki67, labels, df_c = showcase[cond]
        d_u8 = _to_u8(dapi)
        k_u8 = _to_u8(ki67)

        # Composite RGB (Blue=DAPI, Green=Ki-67)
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

        # Classification map (Green=Ki-67+, Blue=Ki-67-)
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
        f"Fluorescence Microscopy Nuclear Segmentation & Ki-67 Quantification "
        f"(Control {ctrl_vals.mean():.1f}% vs Treated {trt_vals.mean():.1f}%, Welch p = {t_p:.4f})",
        fontsize=12.5,
        fontweight="bold",
    )
    fig.tight_layout()
    fig.savefig(OUT_DIR / "segmentation_qc_panel.png", dpi=300)
    plt.close(fig)

    summary = {
        "n_fovs": int(len(df_fov)),
        "total_cells_quantified": int(len(df_all)),
        "mean_count_accuracy_pct": round(float(df_fov["count_accuracy_pct"].mean()), 2),
        "control_ki67_mean_pct": round(float(ctrl_vals.mean()), 2),
        "control_ki67_sd_pct": round(float(ctrl_vals.std(ddof=1)), 2),
        "treated_ki67_mean_pct": round(float(trt_vals.mean()), 2),
        "treated_ki67_sd_pct": round(float(trt_vals.std(ddof=1)), 2),
        "welch_t": round(float(t_stat), 3),
        "welch_p_value": float(t_p),
    }
    (OUT_DIR / "microscopy_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"[Project 4] Quantified {len(df_all)} cells across {len(df_fov)} FOVs; outputs in {OUT_DIR}")


if __name__ == "__main__":
    main()
