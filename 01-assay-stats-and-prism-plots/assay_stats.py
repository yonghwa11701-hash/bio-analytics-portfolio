"""Statistical analysis utilities for wet-lab assays (4PL IC50, qPCR ddCt, ANOVA/non-parametric)."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any

import numpy as np
import pandas as pd
from scipy import optimize, stats


def four_param_logistic(
    x: np.ndarray | float,
    bottom: float,
    top: float,
    ic50: float,
    hill: float,
) -> np.ndarray | float:
    """Four-parameter logistic (Hill) inhibition curve.

    y(x) = bottom + (top - bottom) / (1 + (x / ic50)^hill)
    """
    x_arr = np.asarray(x, dtype=float)
    ratio = np.maximum(x_arr, 1e-12) / max(ic50, 1e-12)
    return bottom + (top - bottom) / (1.0 + np.power(ratio, hill))


@dataclass
class DoseResponseFit:
    compound: str
    ic50_uM: float
    ic50_ci95_low: float
    ic50_ci95_high: float
    hill_slope: float
    bottom_pct: float
    top_pct: float
    r_squared: float
    n_points: int

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def fit_dose_response(
    conc_uM: np.ndarray,
    viability_pct: np.ndarray,
    compound: str,
    n_boot: int = 300,
    seed: int = 42,
) -> DoseResponseFit:
    """Fit a 4PL curve and compute percentile bootstrap 95% CI for IC50."""
    x = np.asarray(conc_uM, dtype=float)
    y = np.asarray(viability_pct, dtype=float)

    mask = x > 0
    x_pos = x[mask]
    y_pos = y[mask]

    p0 = [float(np.min(y_pos)), float(np.max(y_pos)), float(np.median(x_pos)), 1.2]
    bounds = ([0.0, 50.0, 1e-5, 0.2], [50.0, 130.0, 1e4, 6.0])

    popt, _ = optimize.curve_fit(
        four_param_logistic, x_pos, y_pos, p0=p0, bounds=bounds, maxfev=10000
    )
    bottom, top, ic50, hill = [float(v) for v in popt]

    y_pred = four_param_logistic(x_pos, *popt)
    ss_res = float(np.sum((y_pos - y_pred) ** 2))
    ss_tot = float(np.sum((y_pos - np.mean(y_pos)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0

    # Residual-preserving stratified bootstrap by concentration
    rng = np.random.default_rng(seed)
    boot_ic50s: list[float] = []
    unique_c = np.unique(x_pos)
    idx_by_c = [np.where(x_pos == c)[0] for c in unique_c]

    for _ in range(n_boot):
        sampled_idx = np.concatenate(
            [rng.choice(idxs, size=len(idxs), replace=True) for idxs in idx_by_c]
        )
        try:
            b_popt, _ = optimize.curve_fit(
                four_param_logistic,
                x_pos[sampled_idx],
                y_pos[sampled_idx],
                p0=popt,
                bounds=bounds,
                maxfev=4000,
            )
            boot_ic50s.append(float(b_popt[2]))
        except RuntimeError:
            continue

    if len(boot_ic50s) >= 20:
        ci_low, ci_high = [float(v) for v in np.percentile(boot_ic50s, [2.5, 97.5])]
    else:
        ci_low, ci_high = ic50, ic50

    return DoseResponseFit(
        compound=compound,
        ic50_uM=ic50,
        ic50_ci95_low=ci_low,
        ic50_ci95_high=ci_high,
        hill_slope=hill,
        bottom_pct=bottom,
        top_pct=top,
        r_squared=r2,
        n_points=int(len(x_pos)),
    )


def compute_qpcr_ddct(
    df: pd.DataFrame,
    target_col: str = "ct_target",
    ref_col: str = "ct_gapdh",
    group_col: str = "treatment",
    control_group: str = "Vehicle",
) -> pd.DataFrame:
    """Compute Livak & Schmittgen (2001) delta-Ct, delta-delta-Ct, and fold change (2^-ddCt)."""
    out = df.copy()
    out["delta_ct"] = out[target_col] - out[ref_col]
    ctrl_mean_dct = float(out.loc[out[group_col] == control_group, "delta_ct"].mean())
    out["delta_delta_ct"] = out["delta_ct"] - ctrl_mean_dct
    out["fold_change"] = np.power(2.0, -out["delta_delta_ct"])
    out["log2_fold_change"] = -out["delta_delta_ct"]
    return out


def p_to_stars(p: float) -> str:
    if p < 0.0001:
        return "****"
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def run_group_comparison(
    df: pd.DataFrame,
    value_col: str,
    group_col: str = "treatment",
    control_group: str = "Vehicle",
) -> dict[str, Any]:
    """Run assumption checks, one-way ANOVA + Dunnett/Tukey, and Kruskal-Wallis + FDR Mann-Whitney."""
    groups_order = [control_group] + [
        g for g in df[group_col].unique().tolist() if g != control_group
    ]
    arrays = [df.loc[df[group_col] == g, value_col].to_numpy(dtype=float) for g in groups_order]

    # 1. Assumption checks
    shapiro_results = {}
    all_normal = True
    for g, arr in zip(groups_order, arrays):
        stat, p = stats.shapiro(arr)
        shapiro_results[g] = {"W": float(stat), "p_value": float(p)}
        if p < 0.05:
            all_normal = False

    lev_stat, lev_p = stats.levene(*arrays)
    equal_var = bool(lev_p >= 0.05)

    # 2. Parametric: One-way ANOVA + Dunnett vs control + Tukey HSD
    f_stat, anova_p = stats.f_oneway(*arrays)
    dunnett_res = stats.dunnett(*arrays[1:], control=arrays[0])
    dunnett_table = []
    for g, stat_v, p_v in zip(groups_order[1:], dunnett_res.statistic, dunnett_res.pvalue):
        dunnett_table.append(
            {
                "treatment": g,
                "control": control_group,
                "statistic": float(stat_v),
                "p_value": float(p_v),
                "stars": p_to_stars(float(p_v)),
            }
        )

    tukey_res = stats.tukey_hsd(*arrays)
    tukey_pairs = []
    for i in range(len(groups_order)):
        for j in range(i + 1, len(groups_order)):
            p_ij = float(tukey_res.pvalue[i, j])
            tukey_pairs.append(
                {
                    "group1": groups_order[i],
                    "group2": groups_order[j],
                    "mean_diff": float(np.mean(arrays[i]) - np.mean(arrays[j])),
                    "p_value": p_ij,
                    "stars": p_to_stars(p_ij),
                }
            )

    # 3. Non-parametric: Kruskal-Wallis + Mann-Whitney U vs control (BH-FDR)
    kw_stat, kw_p = stats.kruskal(*arrays)
    mw_raw_p = []
    mw_rows = []
    for g, arr in zip(groups_order[1:], arrays[1:]):
        u_stat, p_u = stats.mannwhitneyu(arr, arrays[0], alternative="two-sided")
        mw_raw_p.append(float(p_u))
        mw_rows.append({"treatment": g, "control": control_group, "U": float(u_stat), "p_raw": float(p_u)})
    fdr_p = stats.false_discovery_control(mw_raw_p, method="bh")
    for row, q in zip(mw_rows, fdr_p):
        row["p_adj_bh"] = float(q)
        row["stars"] = p_to_stars(float(q))

    # 4. Descriptive summary
    descriptives = []
    for g, arr in zip(groups_order, arrays):
        descriptives.append(
            {
                "group": g,
                "n": int(len(arr)),
                "mean": float(np.mean(arr)),
                "sd": float(np.std(arr, ddof=1)),
                "sem": float(np.std(arr, ddof=1) / np.sqrt(len(arr))),
                "median": float(np.median(arr)),
                "iqr": float(np.percentile(arr, 75) - np.percentile(arr, 25)),
            }
        )

    return {
        "value_col": value_col,
        "recommended_test": "One-way ANOVA + Dunnett/Tukey"
        if (all_normal and equal_var)
        else "Kruskal-Wallis + BH-FDR Mann-Whitney U",
        "assumptions": {
            "shapiro_wilk": shapiro_results,
            "all_normal_alpha_0.05": all_normal,
            "levene_stat": float(lev_stat),
            "levene_p": float(lev_p),
            "equal_variance_alpha_0.05": equal_var,
        },
        "anova": {"F": float(f_stat), "p_value": float(anova_p)},
        "dunnett_vs_control": dunnett_table,
        "tukey_hsd": tukey_pairs,
        "kruskal_wallis": {"H": float(kw_stat), "p_value": float(kw_p)},
        "mann_whitney_vs_control_bh": mw_rows,
        "descriptives": descriptives,
    }
