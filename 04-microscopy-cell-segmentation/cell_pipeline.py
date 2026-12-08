"""Fluorescence microscopy simulation, watershed nuclear segmentation, and single-cell quantification (ImageJ/QuPath workflow)."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from skimage import feature, filters, measure, morphology, segmentation


def simulate_fluorescence_fov(
    n_cells: int = 55,
    ki67_positive_prob: float = 0.65,
    img_size: int = 512,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """Generate synthetic 2-channel fluorescence microscopy FOV (DAPI + Ki-67) with uneven illumination & noise."""
    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[0:img_size, 0:img_size]

    dapi = np.zeros((img_size, img_size), dtype=np.float64)
    ki67 = np.zeros((img_size, img_size), dtype=np.float64)

    centers: list[tuple[float, float]] = []
    n_true_pos = 0

    for idx in range(n_cells):
        # Intentionally place ~20% of cells close to an existing cell to test watershed splitting
        if idx > 5 and rng.random() < 0.20:
            base_y, base_x = centers[int(rng.integers(0, len(centers)))]
            angle = rng.uniform(0, 2 * np.pi)
            dist = rng.uniform(19.0, 23.0)
            cy = float(np.clip(base_y + dist * math.sin(angle), 28, img_size - 28))
            cx = float(np.clip(base_x + dist * math.cos(angle), 28, img_size - 28))
        else:
            for _ in range(80):
                cy = float(rng.uniform(28, img_size - 28))
                cx = float(rng.uniform(28, img_size - 28))
                if all(math.hypot(cy - py, cx - px) >= 24.0 for py, px in centers):
                    break

        centers.append((cy, cx))
        ry = float(rng.uniform(8.5, 11.5))
        rx = float(rng.uniform(8.5, 11.5))
        theta = float(rng.uniform(0, np.pi))

        dy = yy - cy
        dx = xx - cx
        u = dx * math.cos(theta) + dy * math.sin(theta)
        v = -dx * math.sin(theta) + dy * math.cos(theta)
        r2 = (u / rx) ** 2 + (v / ry) ** 2

        nucleus_profile = np.clip(1.0 - 0.55 * r2, 0.0, 1.0) * (r2 <= 1.0)
        dapi_amp = float(rng.uniform(0.75, 1.0))
        dapi = np.maximum(dapi, dapi_amp * nucleus_profile)

        is_pos = bool(rng.random() < ki67_positive_prob)
        if is_pos:
            n_true_pos += 1
            ki67_amp = float(rng.uniform(0.60, 0.95))
            # Slightly punctate nuclear Ki-67 signal
            ki67 = np.maximum(ki67, ki67_amp * nucleus_profile)

    # Simulate optical PSF blur, uneven illumination vignette, and camera noise
    dapi = ndi.gaussian_filter(dapi, sigma=1.4)
    ki67 = ndi.gaussian_filter(ki67, sigma=1.4)

    illumination = 0.08 + 0.06 * np.exp(
        -((xx - img_size * 0.42) ** 2 + (yy - img_size * 0.45) ** 2) / (2 * (img_size * 0.45) ** 2)
    )
    dapi_noisy = np.clip(dapi + illumination + rng.normal(0.0, 0.025, dapi.shape), 0.0, 1.0)
    ki67_noisy = np.clip(ki67 + 0.05 + rng.normal(0.0, 0.025, ki67.shape), 0.0, 1.0)

    dapi_u16 = (dapi_noisy * 65535.0).astype(np.uint16)
    ki67_u16 = (ki67_noisy * 65535.0).astype(np.uint16)

    gt = {
        "true_n_cells": n_cells,
        "true_ki67_positive": n_true_pos,
        "true_ki67_pct": round(100.0 * n_true_pos / n_cells, 2),
    }
    return dapi_u16, ki67_u16, gt


def segment_nuclei_watershed(
    dapi_img: np.ndarray,
    min_area_px: int = 80,
    min_distance: int = 12,
    min_snr: float = 4.0,
) -> np.ndarray:
    """Background-subtract, SNR-gated Otsu threshold, border-clear, and watershed-split DAPI nuclei."""
    img = dapi_img.astype(np.float64)
    img_range = float(img.max() - img.min())
    if img_range <= 1e-9:
        return np.zeros(img.shape, dtype=np.int32)
    img = (img - img.min()) / img_range

    smooth = ndi.gaussian_filter(img, sigma=1.2)
    bg = ndi.gaussian_filter(img, sigma=32.0)
    diff = smooth - bg
    corrected = np.clip(diff, 0.0, None)
    if float(corrected.max()) <= 1e-6:
        return np.zeros(img.shape, dtype=np.int32)

    # Compute robust background noise (median & MAD) on UNCLIPPED diff so lower-half clipping cannot collapse MAD to 0
    med = float(np.median(diff))
    mad = float(np.median(np.abs(diff - med))) * 1.4826
    snr_floor = max(med, 0.0) + min_snr * max(mad, 1e-4)
    if float(np.percentile(corrected, 99.5)) < snr_floor:
        return np.zeros(img.shape, dtype=np.int32)

    thresh = max(float(filters.threshold_otsu(corrected)), snr_floor)
    binary = corrected > thresh
    binary = ndi.binary_fill_holes(binary)
    binary = morphology.remove_small_objects(binary, max_size=min_area_px - 1)
    if not np.any(binary):
        return np.zeros(img.shape, dtype=np.int32)

    distance = ndi.distance_transform_edt(binary)
    distance_smooth = ndi.gaussian_filter(distance, sigma=1.5)
    coords = feature.peak_local_max(
        distance_smooth, min_distance=min_distance, labels=binary.astype(np.int32)
    )
    if len(coords) == 0:
        return np.zeros(img.shape, dtype=np.int32)

    markers = np.zeros(binary.shape, dtype=np.int32)
    for idx, (r, c) in enumerate(coords, start=1):
        markers[r, c] = idx
    markers = ndi.label(markers > 0)[0]

    labels = segmentation.watershed(-distance_smooth, markers, mask=binary)
    labels = segmentation.clear_border(labels)
    labels = morphology.remove_small_objects(labels, max_size=min_area_px - 1)
    if not np.any(labels):
        return np.zeros(img.shape, dtype=np.int32)
    labels, _, _ = segmentation.relabel_sequential(labels)
    return labels


_CELL_FEATURE_COLUMNS = [
    "cell_id",
    "centroid_y",
    "centroid_x",
    "area_px",
    "circularity",
    "eccentricity",
    "dapi_mean",
    "ki67_mean",
    "ki67_positive",
]


def quantify_cells(
    labels: np.ndarray,
    dapi_img: np.ndarray,
    ki67_img: np.ndarray,
    ki67_z_thresh: float = 4.0,
) -> pd.DataFrame:
    """Extract QuPath-style single-cell morphology and Ki-67 marker positivity features."""
    if not np.any(labels > 0):
        return pd.DataFrame(columns=_CELL_FEATURE_COLUMNS)

    bg_mask = labels == 0
    if np.any(bg_mask):
        ki67_bg_median = float(np.median(ki67_img[bg_mask]))
        ki67_bg_mad = float(np.median(np.abs(ki67_img[bg_mask] - ki67_bg_median))) * 1.4826
    else:
        ki67_bg_median = float(np.median(ki67_img))
        ki67_bg_mad = 1.0
    pos_cutoff = ki67_bg_median + ki67_z_thresh * max(ki67_bg_mad, 1.0)

    dapi_props = measure.regionprops(labels, intensity_image=dapi_img)
    ki67_props = {p.label: p for p in measure.regionprops(labels, intensity_image=ki67_img)}

    rows = []
    for prop in dapi_props:
        k_prop = ki67_props[prop.label]
        perim = max(float(prop.perimeter), 1e-6)
        circularity = min(4.0 * math.pi * float(prop.area) / (perim ** 2), 1.0)
        ki67_mean = float(k_prop.intensity_mean)
        rows.append(
            {
                "cell_id": int(prop.label),
                "centroid_y": round(float(prop.centroid[0]), 2),
                "centroid_x": round(float(prop.centroid[1]), 2),
                "area_px": int(prop.area),
                "circularity": round(circularity, 3),
                "eccentricity": round(float(prop.eccentricity), 3),
                "dapi_mean": round(float(prop.intensity_mean), 1),
                "ki67_mean": round(ki67_mean, 1),
                "ki67_positive": bool(ki67_mean > pos_cutoff),
            }
        )
    return pd.DataFrame(rows, columns=_CELL_FEATURE_COLUMNS)
