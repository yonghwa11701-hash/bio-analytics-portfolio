"""Project 1: Wet-lab dose-response (4PL IC50), qPCR ddCt statistics, Prism-style plots, and Excel export."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill
import pandas as pd

from assay_stats import (
    compute_qpcr_ddct,
    fit_dose_response,
    four_param_logistic,
    run_group_comparison,
)

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"
OUT_DIR = BASE_DIR / "outputs"


def generate_dose_response_dataset(seed: int = 2026) -> pd.DataFrame:
    """Simulate a 9-point dose-response viability assay (n=4 replicates/conc) for 3 kinase inhibitors."""
    rng = np.random.default_rng(seed)
    concentrations = np.array([0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0])
    specs = {
        "Compound_A (Potent)": {"bottom": 6.0, "top": 100.0, "ic50": 0.085, "hill": 1.35},
        "Compound_B (Moderate)": {"bottom": 10.0, "top": 99.0, "ic50": 0.92, "hill": 1.15},
        "Compound_C (Weak)": {"bottom": 18.0, "top": 101.0, "ic50": 6.40, "hill": 0.95},
    }
    rows = []
    for comp, params in specs.items():
        for c in concentrations:
            mean_v = float(four_param_logistic(c, **params))
            for rep in range(1, 5):
                val = float(np.clip(mean_v + rng.normal(0.0, 3.2), 0.5, 115.0))
                rows.append(
                    {
                        "compound": comp,
                        "conc_uM": float(c),
                        "replicate": rep,
                        "viability_pct": round(val, 2),
                    }
                )
    return pd.DataFrame(rows)


def generate_qpcr_dataset(seed: int = 2026) -> pd.DataFrame:
    """Simulate RT-qPCR Ct data for target gene (CDKN1A / p21) normalized to GAPDH (n=6 bio reps/group)."""
    rng = np.random.default_rng(seed + 7)
    # Lower target Ct = higher expression. Control dCt ~ 6.0
    group_dct_means = {
        "Vehicle": 6.00,
        "Compound_A_0.1uM": 3.70,  # ~4.9x induction
        "Compound_A_1.0uM": 2.45,  # ~11.7x induction
        "Compound_B_1.0uM": 4.95,  # ~2.1x induction
        "Compound_C_1.0uM": 5.82,  # ~1.13x (ns)
    }
    rows = []
    for group, target_dct in group_dct_means.items():
        for rep in range(1, 7):
            ct_gapdh = float(18.2 + rng.normal(0.0, 0.22))
            ct_target = float(ct_gapdh + target_dct + rng.normal(0.0, 0.28))
            rows.append(
                {
                    "sample_id": f"{group}_R{rep}",
                    "treatment": group,
                    "bio_replicate": rep,
                    "ct_gapdh": round(ct_gapdh, 3),
                    "ct_target": round(ct_target, 3),
                }
            )
    return pd.DataFrame(rows)


def plot_dose_response(df: pd.DataFrame, fits: list[dict], out_prefix: Path) -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 1.2,
            "xtick.major.width": 1.2,
            "ytick.major.width": 1.2,
        }
    )
    colors = ["#1b9e77", "#d95f02", "#7570b3"]
    markers = ["o", "s", "^"]

    fig, ax = plt.subplots(figsize=(7.2, 4.8), dpi=300)
    x_grid = np.logspace(-3.2, 1.6, 300)

    for (fit, color, marker) in zip(fits, colors, markers):
        comp = fit["compound"]
        sub = df[df["compound"] == comp]
        grouped = sub.groupby("conc_uM")["viability_pct"].agg(["mean", "std"]).reset_index()

        ax.errorbar(
            grouped["conc_uM"],
            grouped["mean"],
            yerr=grouped["std"],
            fmt=marker,
            color=color,
            markersize=6,
            capsize=3,
            elinewidth=1.1,
            alpha=0.9,
        )
        y_fit = four_param_logistic(
            x_grid, fit["bottom_pct"], fit["top_pct"], fit["ic50_uM"], fit["hill_slope"]
        )
        label = (
            f"{comp}\n"
            f"  IC50 = {fit['ic50_uM']:.3f} uM "
            f"(95% CI: {fit['ic50_ci95_low']:.3f}-{fit['ic50_ci95_high']:.3f}, R2={fit['r_squared']:.3f})"
        )
        ax.plot(x_grid, y_fit, color=color, linewidth=2.0, label=label)
        ax.axvline(fit["ic50_uM"], color=color, linestyle=":", linewidth=1.0, alpha=0.6)

    ax.axhline(50.0, color="#666666", linestyle="--", linewidth=0.9, alpha=0.7)
    ax.set_xscale("log")
    ax.set_ylim(-5, 118)
    ax.set_xlabel("Compound Concentration (uM, log10 scale)", fontsize=11, fontweight="bold")
    ax.set_ylabel("Cell Viability (% of DMSO Control)", fontsize=11, fontweight="bold")
    ax.set_title("4-Parameter Logistic Dose-Response Curves (Mean +/- SD, n=4)", fontsize=12, fontweight="bold")
    ax.legend(frameon=True, facecolor="white", framealpha=0.88, edgecolor="none", fontsize=8.0, loc="lower left")
    fig.tight_layout()
    fig.savefig(f"{out_prefix}.png", dpi=300)
    fig.savefig(f"{out_prefix}.svg")
    plt.close(fig)


def plot_qpcr_prism(
    df_qpcr: pd.DataFrame,
    fc_stats: dict,
    log2_stats: dict,
    out_prefix: Path,
) -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 1.2,
        }
    )
    groups = [d["group"] for d in fc_stats["descriptives"]]
    means = [d["mean"] for d in fc_stats["descriptives"]]
    sds = [d["sd"] for d in fc_stats["descriptives"]]
    palette = ["#6c757d", "#2a9d8f", "#1d3557", "#e76f51", "#e9c46a"]

    # Significance tests are computed on variance-stabilized log2(FC) / ddCt
    stars_map = {row["treatment"]: row["stars"] for row in log2_stats["dunnett_vs_control"]}

    fig, ax = plt.subplots(figsize=(7.6, 5.0), dpi=300)
    x = np.arange(len(groups))

    ax.bar(
        x,
        means,
        yerr=sds,
        capsize=4,
        color=palette[: len(groups)],
        alpha=0.80,
        edgecolor="#222222",
        linewidth=1.0,
        width=0.58,
        error_kw={"elinewidth": 1.3, "ecolor": "#222222"},
        zorder=2,
    )

    rng = np.random.default_rng(123)
    for idx, g in enumerate(groups):
        vals = df_qpcr.loc[df_qpcr["treatment"] == g, "fold_change"].to_numpy()
        jitter = rng.uniform(-0.13, 0.13, size=len(vals))
        ax.scatter(
            np.full_like(vals, idx, dtype=float) + jitter,
            vals,
            color="#111111",
            facecolor="white",
            edgecolor="#111111",
            linewidth=1.1,
            s=36,
            zorder=3,
        )
        if g in stars_map:
            top_y = float(max(vals.max(), means[idx] + sds[idx])) + 0.65
            ax.text(
                idx,
                top_y,
                stars_map[g],
                ha="center",
                va="bottom",
                fontsize=11,
                fontweight="bold",
                color="#111111",
            )

    ax.axhline(1.0, color="#666666", linestyle="--", linewidth=0.9, zorder=1)
    ax.set_xticks(x)
    ax.set_xticklabels([g.replace("_", "\n") for g in groups], fontsize=9.5)
    ax.set_ylabel("CDKN1A Relative Expression (2^-ddCt vs Vehicle)", fontsize=10.5, fontweight="bold")
    ax.set_title(
        f"RT-qPCR Induction (Mean +/- SD, n=6; log2-FC ANOVA p = {log2_stats['anova']['p_value']:.2e})",
        fontsize=11.5,
        fontweight="bold",
    )
    ax.set_ylim(0, max(df_qpcr["fold_change"].max() * 1.22, 15.0))
    fig.tight_layout()
    fig.savefig(f"{out_prefix}.png", dpi=300)
    fig.savefig(f"{out_prefix}.svg")
    plt.close(fig)


def run_real_qpcr_benchmark() -> tuple[pd.DataFrame, dict]:
    """Analyze real published RT-qPCR data (Livak & Schmittgen 2001 Methods; Ahmed & Kim 2018 PeerJ ct1.csv).

    12 samples: 6 Human Brain (reference) + 6 Human Kidney replicates for c-myc normalized to GAPDH.
    """
    raw = pd.read_csv(DATA_DIR / "real_qpcr_ct1_ahmed2018.csv")
    df = pd.DataFrame(
        {
            "sample_id": [f"Brain_R{i}" for i in range(1, 7)] + [f"Kidney_R{i}" for i in range(1, 7)],
            "tissue": ["Brain"] * 6 + ["Kidney"] * 6,
            "ct_gapdh": raw["GAPDH"].astype(float),
            "ct_cmyc": raw["c_myc"].astype(float),
        }
    )
    df = compute_qpcr_ddct(
        df,
        target_col="ct_cmyc",
        ref_col="ct_gapdh",
        group_col="tissue",
        control_group="Brain",
    )
    from scipy import stats

    b_log2 = df.loc[df["tissue"] == "Brain", "log2_fold_change"].to_numpy()
    k_log2 = df.loc[df["tissue"] == "Kidney", "log2_fold_change"].to_numpy()
    t_stat, t_p = stats.ttest_ind(k_log2, b_log2, equal_var=False)
    u_stat, u_p = stats.mannwhitneyu(k_log2, b_log2, alternative="two-sided")
    k_fc = df.loc[df["tissue"] == "Kidney", "fold_change"].to_numpy()
    b_fc = df.loc[df["tissue"] == "Brain", "fold_change"].to_numpy()

    res = {
        "source": "Livak & Schmittgen (2001) Methods 25:402-408 / Ahmed & Kim (2018) PeerJ 6:e4473 (ct1.csv)",
        "target_gene": "c-myc",
        "reference_gene": "GAPDH",
        "control_group": "Brain",
        "n_per_group": 6,
        "brain_mean_fc": round(float(b_fc.mean()), 3),
        "kidney_mean_fc": round(float(k_fc.mean()), 3),
        "kidney_sd_fc": round(float(k_fc.std(ddof=1)), 3),
        "kidney_mean_log2_fc": round(float(k_log2.mean()), 3),
        "welch_t_log2": round(float(t_stat), 3),
        "welch_p_log2": float(t_p),
        "mann_whitney_u": float(u_stat),
        "mann_whitney_p": float(u_p),
    }
    return df, res


def plot_real_qpcr(df_real: pd.DataFrame, real_res: dict, out_prefix: Path) -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 1.2,
        }
    )
    groups = ["Brain", "Kidney"]
    means = [float(df_real.loc[df_real["tissue"] == g, "fold_change"].mean()) for g in groups]
    sds = [float(df_real.loc[df_real["tissue"] == g, "fold_change"].std(ddof=1)) for g in groups]

    fig, ax = plt.subplots(figsize=(5.4, 4.6), dpi=300)
    x = np.arange(2)
    ax.bar(
        x,
        means,
        yerr=sds,
        capsize=5,
        width=0.52,
        color=["#6c757d", "#2a9d8f"],
        alpha=0.85,
        edgecolor="#222222",
        linewidth=1.1,
        zorder=2,
    )
    rng = np.random.default_rng(42)
    for idx, g in enumerate(groups):
        vals = df_real.loc[df_real["tissue"] == g, "fold_change"].to_numpy()
        ax.scatter(
            np.full_like(vals, idx, dtype=float) + rng.uniform(-0.1, 0.1, len(vals)),
            vals,
            facecolor="white",
            edgecolor="#111111",
            linewidth=1.1,
            s=42,
            zorder=3,
        )
    y_br = max(means[1] + sds[1], df_real["fold_change"].max()) + 0.55
    ax.plot([0, 0, 1, 1], [y_br - 0.15, y_br, y_br, y_br - 0.15], color="#111111", linewidth=1.2)
    ax.text(0.5, y_br + 0.12, f"****  (Welch p = {real_res['welch_p_log2']:.2e})", ha="center", va="bottom", fontsize=9.5, fontweight="bold")
    ax.axhline(1.0, color="#666666", linestyle="--", linewidth=0.9, zorder=1)
    ax.set_xticks(x)
    ax.set_xticklabels(["Human Brain\n(Reference, n=6)", "Human Kidney\n(n=6)"], fontsize=10)
    ax.set_ylabel("c-myc Relative Expression (2^-ddCt vs Brain)", fontsize=10, fontweight="bold")
    ax.set_title("Real RT-qPCR Benchmark (Livak & Schmittgen 2001)", fontsize=11, fontweight="bold")
    ax.set_ylim(0, y_br + 1.2)
    fig.tight_layout()
    fig.savefig(f"{out_prefix}.png", dpi=300)
    fig.savefig(f"{out_prefix}.svg")
    plt.close(fig)


def export_excel_workbook(
    df_dr: pd.DataFrame,
    fits: list[dict],
    df_qpcr: pd.DataFrame,
    qpcr_stats: dict,
    df_real_qpcr: pd.DataFrame,
    xlsx_path: Path,
) -> None:
    """Create a lab-ready formatted multi-sheet Excel workbook."""
    wb = openpyxl.Workbook()
    header_fill = PatternFill(start_color="1D3557", end_color="1D3557", fill_type="solid")
    header_font = Font(color="FFFFFF", bold=True)
    sig_fill = PatternFill(start_color="D8F3DC", end_color="D8F3DC", fill_type="solid")

    def write_table(ws, df: pd.DataFrame, highlight_col: str | None = None):
        ws.append(list(df.columns))
        for cell in ws[1]:
            cell.fill = header_fill
            cell.font = header_font
            cell.alignment = Alignment(horizontal="center")
        for row_vals in df.itertuples(index=False):
            ws.append(list(row_vals))
        if highlight_col and highlight_col in df.columns:
            col_idx = list(df.columns).index(highlight_col) + 1
            for r in range(2, ws.max_row + 1):
                val = ws.cell(row=r, column=col_idx).value
                if isinstance(val, str) and "*" in val:
                    ws.cell(row=r, column=col_idx).fill = sig_fill
        for col in ws.columns:
            max_len = max(len(str(c.value or "")) for c in col)
            ws.column_dimensions[col[0].column_letter].width = min(max_len + 4, 36)

    ws1 = wb.active
    ws1.title = "IC50_Summary"
    write_table(ws1, pd.DataFrame(fits))

    ws2 = wb.create_sheet("qPCR_Dunnett_Stats")
    write_table(ws2, pd.DataFrame(qpcr_stats["dunnett_vs_control"]), highlight_col="stars")

    ws3 = wb.create_sheet("qPCR_Descriptives")
    write_table(ws3, pd.DataFrame(qpcr_stats["descriptives"]))

    ws4 = wb.create_sheet("Raw_Dose_Response")
    write_table(ws4, df_dr)

    ws5 = wb.create_sheet("Raw_qPCR_ddCt")
    write_table(ws5, df_qpcr)

    ws6 = wb.create_sheet("Real_qPCR_Livak2001")
    write_table(ws6, df_real_qpcr)

    wb.save(xlsx_path)


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    df_dr = generate_dose_response_dataset()
    df_dr.to_csv(DATA_DIR / "dose_response.csv", index=False)

    df_qpcr_raw = generate_qpcr_dataset()
    df_qpcr = compute_qpcr_ddct(df_qpcr_raw)
    df_qpcr.to_csv(DATA_DIR / "qpcr_expression.csv", index=False)

    df_real_qpcr, real_qpcr_res = run_real_qpcr_benchmark()
    df_real_qpcr.to_csv(OUT_DIR / "real_qpcr_cmyc_results.csv", index=False)

    fits = [
        fit_dose_response(
            sub["conc_uM"].to_numpy(),
            sub["viability_pct"].to_numpy(),
            compound=comp,
        ).to_dict()
        for comp, sub in df_dr.groupby("compound", sort=False)
    ]

    # Run statistical tests on log2_fold_change (variance-stabilized) and fold_change
    qpcr_stats_log2 = run_group_comparison(df_qpcr, value_col="log2_fold_change")
    qpcr_stats_fc = run_group_comparison(df_qpcr, value_col="fold_change")

    plot_dose_response(df_dr, fits, OUT_DIR / "dose_response_curves")
    plot_qpcr_prism(df_qpcr, qpcr_stats_fc, qpcr_stats_log2, OUT_DIR / "qpcr_prism_plot")
    plot_real_qpcr(df_real_qpcr, real_qpcr_res, OUT_DIR / "real_qpcr_cmyc_livak2001")
    export_excel_workbook(
        df_dr, fits, df_qpcr, qpcr_stats_log2, df_real_qpcr, OUT_DIR / "wetlab_assay_workbook.xlsx"
    )

    summary = {
        "dose_response_fits": fits,
        "qpcr_stats_log2_fc": qpcr_stats_log2,
        "qpcr_stats_fold_change": qpcr_stats_fc,
        "real_qpcr_livak2001": real_qpcr_res,
    }
    (OUT_DIR / "assay_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"[Project 1] Wrote outputs to {OUT_DIR}")


if __name__ == "__main__":
    main()
