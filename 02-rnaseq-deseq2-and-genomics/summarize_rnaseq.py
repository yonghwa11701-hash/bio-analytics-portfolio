"""Project 2 (Python Bridge): Summarize DESeq2 airway results and render a Z-scored top-20 DEG heatmap."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent
OUT_DIR = BASE_DIR / "outputs"


def main() -> None:
    res = pd.read_csv(OUT_DIR / "deseq2_results.csv")
    meta = pd.read_csv(OUT_DIR / "deseq2_run_metadata.csv").iloc[0].to_dict()
    vst = pd.read_csv(OUT_DIR / "vst_top20_degs.csv")
    pca = pd.read_csv(OUT_DIR / "pca_coordinates.csv")

    sample_cols = [c for c in vst.columns if c not in ("ensembl_id", "label")]
    # Sort samples: untrt first, then trt
    dex_map = dict(zip(pca["name"], pca["dex"]))
    sample_cols = sorted(sample_cols, key=lambda s: (0 if dex_map.get(s) == "untrt" else 1, s))

    mat = vst[sample_cols].to_numpy(dtype=float)
    row_means = mat.mean(axis=1, keepdims=True)
    row_stds = np.where(mat.std(axis=1, keepdims=True) == 0, 1.0, mat.std(axis=1, keepdims=True))
    zmat = (mat - row_means) / row_stds

    fig, ax = plt.subplots(figsize=(8.2, 6.6), dpi=300)
    im = ax.imshow(zmat, cmap="RdBu_r", aspect="auto", vmin=-2.0, vmax=2.0)
    ax.set_yticks(np.arange(len(vst)))
    ax.set_yticklabels(vst["label"].tolist(), fontsize=8.5)
    col_labels = [f"{s}\n({dex_map.get(s, '')})" for s in sample_cols]
    ax.set_xticks(np.arange(len(sample_cols)))
    ax.set_xticklabels(col_labels, fontsize=8.5, rotation=25, ha="right")
    ax.set_title(
        "Top 20 Differentially Expressed Genes (DESeq2 VST Row Z-Score, airway)",
        fontsize=11.5,
        fontweight="bold",
    )
    cbar = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.03)
    cbar.set_label("Row Z-Score (VST Expression)", fontsize=9.5)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "top20_deg_heatmap.png", dpi=300)
    plt.close(fig)

    top5 = res.dropna(subset=["padj"]).head(5)[
        ["ensembl_id", "gene_symbol", "baseMean", "log2FoldChange", "padj"]
    ].fillna("")

    summary = {
        "dataset": "airway (Himes et al. 2014, PLOS ONE; Bioconductor)",
        "design": "~ cell + dex (trt vs untrt)",
        "metadata": {k: (int(v) if isinstance(v, (int, np.integer)) else float(v)) for k, v in meta.items()},
        "top5_degs": top5.to_dict(orient="records"),
    }
    (OUT_DIR / "rnaseq_metrics.json").write_text(json.dumps(summary, indent=2))
    print(f"[Project 2 Python] Wrote heatmap and rnaseq_metrics.json to {OUT_DIR}")


if __name__ == "__main__":
    main()
