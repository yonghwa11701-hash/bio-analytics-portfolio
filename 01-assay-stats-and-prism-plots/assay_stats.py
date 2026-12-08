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
    status: str  # "ok", "inactive", "out_of_range", "fit_failed"
    ic50_uM: float | None
    ic50_ci95_low: float | None
    ic50_ci95_high: float | None
    hill_slope: float | None
    bottom_pct: float | None
    top_pct: float | None
    r_squared: float | None
    n_points: int

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def fit_dose_response(
    conc_uM: np.ndarray,
    viability_pct: np.ndarray,
    compound: str,
) -> DoseResponseFit:
    """Fit a 4PL curve and compute GraphPad Prism-style log-scale Student-t 95% CI for IC50.

    Handles non-finite entries, flat/inactive curves, out-of-range IC50s, and singular covariance cleanly.
    """
    x = np.asarray(conc_uM, dtype=float)
    y = np.asarray(viability_pct, dtype=float)

    mask = np.isfinite(x) & np.isfinite(y) & (x > 0)
    x_pos = x[mask]
    y_pos = y[mask]

    if len(x_pos) < 5:
        return DoseResponseFit(
            compound=compound,
            status="fit_failed",
            ic50_uM=None,
            ic50_ci95_low=None,
            ic50_ci95_high=None,
            hill_slope=None,
            bottom_pct=None,
            top_pct=None,
            r_squared=None,
            n_points=int(len(x_pos)),
        )

    # Check if compound ever achieves meaningful inhibition (< 60% viability at high conc)
    max_conc = float(np.max(x_pos))
    min_conc = float(np.min(x_pos))
    high_conc_mean = float(np.mean(y_pos[x_pos >= max_conc * 0.5]))
    if high_conc_mean > 65.0 and float(np.min(y_pos)) > 55.0:
        return DoseResponseFit(
            compound=compound,
            status="inactive",
            ic50_uM=None,
            ic50_ci95_low=None,
            ic50_ci95_high=None,
            hill_slope=None,
            bottom_pct=float(np.min(y_pos)),
            top_pct=float(np.max(y_pos)),
            r_squared=None,
            n_points=int(len(x_pos)),
        )

    lower = np.array([0.0, 50.0, 1e-6, 0.2], dtype=float)
    upper = np.array([60.0, 130.0, 1e5, 6.0], dtype=float)
    p0 = np.array(
        [
            float(np.clip(np.min(y_pos), lower[0] + 1e-3, upper[0] - 1e-3)),
            float(np.clip(np.max(y_pos), lower[1] + 1e-3, upper[1] - 1e-3)),
            float(np.clip(np.median(x_pos), lower[2] * 10, upper[2] * 0.1)),
            1.2,
        ],
        dtype=float,
    )

    try:
        popt, pcov = optimize.curve_fit(
            four_param_logistic, x_pos, y_pos, p0=p0, bounds=(lower, upper), maxfev=12000
        )
    except (RuntimeError, ValueError):
        return DoseResponseFit(
            compound=compound,
            status="fit_failed",
            ic50_uM=None,
            ic50_ci95_low=None,
            ic50_ci95_high=None,
            hill_slope=None,
            bottom_pct=None,
            top_pct=None,
            r_squared=None,
            n_points=int(len(x_pos)),
        )

    bottom, top, ic50, hill = [float(v) for v in popt]
    y_pred = four_param_logistic(x_pos, *popt)
    ss_res = float(np.sum((y_pos - y_pred) ** 2))
    ss_tot = float(np.sum((y_pos - np.mean(y_pos)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0

    # Student-t log-scale asymptotic 95% CI (GraphPad Prism standard for logIC50)
    ci_low: float | None = None
    ci_high: float | None = None
    dof = len(x_pos) - 4
    if dof > 0 and pcov is not None and np.isfinite(pcov[2, 2]) and pcov[2, 2] >= 0:
        t_crit = float(stats.t.ppf(0.975, dof))
        se_ic50 = float(np.sqrt(pcov[2, 2]))
        se_log_ic50 = se_ic50 / max(ic50, 1e-12)
        if np.isfinite(se_log_ic50) and se_log_ic50 < 20.0:
            ci_low = float(ic50 * np.exp(-t_crit * se_log_ic50))
            ci_high = float(ic50 * np.exp(t_crit * se_log_ic50))

    status = "ok"
    if ic50 < min_conc or ic50 > max_conc:
        status = "out_of_range"

    return DoseResponseFit(
        compound=compound,
        status=status,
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
    required = {target_col, ref_col, group_col}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing required qPCR columns: {sorted(missing)}")

    ctrl_mask = df[group_col] == control_group
    if not ctrl_mask.any():
        raise ValueError(
            f"Control group '{control_group}' not found in column '{group_col}' "
            f"(available: {df[group_col].unique().tolist()})"
        )

    out = df.copy()
    out["delta_ct"] = out[target_col].astype(float) - out[ref_col].astype(float)
    ctrl_mean_dct = float(out.loc[ctrl_mask, "delta_ct"].mean())
    if not np.isfinite(ctrl_mean_dct):
        raise ValueError(f"Control group '{control_group}' has no finite delta_ct values.")

    out["delta_delta_ct"] = out["delta_ct"] - ctrl_mean_dct
    out["fold_change"] = np.power(2.0, -out["delta_delta_ct"])
    out["log2_fold_change"] = -out["delta_delta_ct"]
    return out


def p_to_stars(p: float) -> str:
    if not np.isfinite(p):
        return "na"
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
    clean = df[[group_col, value_col]].dropna()
    available_groups = clean[group_col].unique().tolist()
    if control_group not in available_groups:
        raise ValueError(f"Control group '{control_group}' not found in '{group_col}'.")
    if len(available_groups) < 2:
        raise ValueError("Need at least 2 groups for comparison.")

    groups_order = [control_group] + [g for g in available_groups if g != control_group]
    arrays = [clean.loc[clean[group_col] == g, value_col].to_numpy(dtype=float) for g in groups_order]

    # 1. Assumption checks (Shapiro-Wilk requires n >= 3)
    shapiro_results: dict[str, dict[str, float | None]] = {}
    all_normal = True
    for g, arr in zip(groups_order, arrays):
        if len(arr) < 3:
            shapiro_results[g] = {"W": None, "p_value": None}
            all_normal = False
        else:
            stat, p = stats.shapiro(arr)
            p_val = float(p)
            shapiro_results[g] = {"W": float(stat), "p_value": p_val}
            if not np.isfinite(p_val) or p_val < 0.05:
                all_normal = False

    if all(len(a) >= 2 for a in arrays):
        lev_stat, lev_p = stats.levene(*arrays)
        lev_stat_f, lev_p_f = float(lev_stat), float(lev_p)
        equal_var = bool(np.isfinite(lev_p_f) and lev_p_f >= 0.05)
    else:
        lev_stat_f, lev_p_f, equal_var = None, None, False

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
        sd_v = float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0
        descriptives.append(
            {
                "group": g,
                "n": int(len(arr)),
                "mean": float(np.mean(arr)),
                "sd": sd_v,
                "sem": float(sd_v / np.sqrt(len(arr))),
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
            "levene_stat": lev_stat_f,
            "levene_p": lev_p_f,
            "equal_variance_alpha_0.05": equal_var,
        },
        "anova": {"F": float(f_stat), "p_value": float(anova_p)},
        "dunnett_vs_control": dunnett_table,
        "tukey_hsd": tukey_pairs,
        "kruskal_wallis": {"H": float(kw_stat), "p_value": float(kw_p)},
        "mann_whitney_vs_control_bh": mw_rows,
        "descriptives": descriptives,
    }
