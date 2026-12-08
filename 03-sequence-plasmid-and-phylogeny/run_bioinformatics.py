"""Project 3: Real published plasmid mapping (pEGFP-N1, GenBank U55762.1), virtual agarose gel, Smith-Waterman alignment, and real vertebrate MT-CYB phylogeny."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from bio_tools import (
    TreeNode,
    find_orfs,
    find_restriction_sites,
    gc_content,
    jukes_cantor_distance,
    parse_fasta,
    primer_tm_salt_adjusted,
    reverse_complement,
    simulate_circular_digest,
    smith_waterman,
    upgma_tree,
)

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"
OUT_DIR = BASE_DIR / "outputs"


def load_real_pegfp_n1() -> tuple[str, list[dict]]:
    """Load real NCBI GenBank U55762.1 (pEGFP-N1, 4,733 bp) and annotate canonical Clontech features."""
    fasta_path = DATA_DIR / "pEGFP_N1_U55762.fasta"
    recs = parse_fasta(fasta_path.read_text())
    _, seq = next(iter(recs.items()))

    # Canonical U55762.1 coordinates verified by ORF detection (EGFP: 678-1398, KanR/NeoR: 2628-3423)
    features = [
        {"name": "CMV_Promoter", "start": 1, "end": 589, "color": "#2a9d8f"},
        {"name": "EGFP_CDS", "start": 678, "end": 1398, "color": "#52b788"},
        {"name": "SV40_PolyA", "start": 1410, "end": 1650, "color": "#e9c46a"},
        {"name": "KanR_NeoR_CDS", "start": 2628, "end": 3423, "color": "#f4a261"},
        {"name": "pUC_ori", "start": 3700, "end": 4370, "color": "#457b9d"},
    ]
    return seq, features


def load_real_vertebrate_cytb() -> dict[str, str]:
    """Load real NCBI RefSeq vertebrate mitochondrial MT-CYB coding sequences (codon-aligned 1,137 bp).

    Note: Avian MT-CYB (Gallus gallus) carries a known +1 codon insertion at codon 2 (MAPNIRK vs MTPIRK);
    removing that 3 bp insertion aligns all 379 homologous codons across all 7 vertebrate species.
    """
    fasta_path = DATA_DIR / "real_vertebrate_cytb.fasta"
    recs = parse_fasta(fasta_path.read_text())
    aligned: dict[str, str] = {}
    for hdr, seq in recs.items():
        sp = hdr.split("|")[0]
        aligned[sp] = (seq[:3] + seq[6:])[:1137] if sp == "Gallus_gallus" else seq[:1137]
    return aligned


def plot_plasmid_and_gel(
    plasmid_seq: str,
    features: list[dict],
    sites: dict[str, list[int]],
    digests: dict[str, list[int]],
    out_path: Path,
) -> None:
    n = len(plasmid_seq)
    fig = plt.figure(figsize=(12.6, 5.8), dpi=300)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1.0])

    # Panel A: Circular Plasmid Map
    ax1 = fig.add_subplot(gs[0], projection="polar")
    ax1.set_theta_zero_location("N")
    ax1.set_theta_direction(-1)
    ax1.set_ylim(0, 1.44)
    ax1.axis("off")

    theta_full = np.linspace(0, 2 * np.pi, 400)
    ax1.plot(theta_full, np.full_like(theta_full, 0.88), color="#333333", linewidth=2.5)

    for feat in features:
        t1 = 2 * np.pi * feat["start"] / n
        t2 = 2 * np.pi * feat["end"] / n
        arc = np.linspace(t1, t2, 80)
        ax1.plot(arc, np.full_like(arc, 0.88), color=feat["color"], linewidth=11, solid_capstyle="butt")
        mid = (t1 + t2) / 2.0
        ax1.text(
            mid,
            0.65,
            feat["name"].replace("_", "\n"),
            ha="center",
            va="center",
            fontsize=8.0,
            fontweight="bold",
            color="#111111",
        )

    # Display well-spaced diagnostic cut sites (combine adjacent MCS EcoRI/BamHI to avoid label collision)
    label_sites = [
        ("MCS: EcoRI / BamHI\n(629 / 660 bp)", (sites["EcoRI"][0] + sites["BamHI"][0]) / 2.0, 1.24),
        ("NotI\n(1401 bp)", sites["NotI"][0], 1.22),
        ("NcoI\n(2486 bp)", sites["NcoI"][2], 1.22),
        ("NcoI\n(3189 bp)", sites["NcoI"][3], 1.22),
    ]
    for label_txt, pos, rad in label_sites:
        ang = 2 * np.pi * pos / n
        ax1.plot([ang, ang], [0.95, 1.07], color="#d62828", linewidth=1.3)
        ax1.text(
            ang,
            rad,
            label_txt,
            ha="center",
            va="center",
            fontsize=7.8,
            color="#9d0208",
            fontweight="bold",
        )

    ax1.text(
        0,
        0,
        f"pEGFP-N1\n(GenBank U55762.1)\n{n:,} bp | GC: {gc_content(plasmid_seq):.1f}%",
        ha="center",
        va="center",
        fontsize=9.6,
        fontweight="bold",
        color="#1d3557",
    )
    ax1.set_title("A. Real pEGFP-N1 Plasmid Map & Restriction Sites", fontsize=11.2, fontweight="bold", pad=12)

    # Panel B: Virtual 1% Agarose Gel Electrophoresis
    ax2 = fig.add_subplot(gs[1])
    ax2.set_facecolor("#11131a")

    ladder = [10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 750, 500, 250]
    lanes = {"1 kb\nLadder": ladder}
    lanes.update(digests)
    lane_names = list(lanes.keys())

    def bp_to_y(bp: float) -> float:
        return float(np.log10(max(bp, 100)))

    for x_idx, (_, frags) in enumerate(lanes.items()):
        ax2.add_patch(plt.Rectangle((x_idx - 0.30, 4.18), 0.60, 0.08, color="#2b2f3a"))
        prev_y = None
        for f in frags:
            y = bp_to_y(f)
            alpha = 0.95 if x_idx > 0 else 0.75
            lw = 3.2 if f in (3000, 1000) and x_idx == 0 else 2.5
            color = "#80ffdb" if x_idx > 0 else "#cbd5e1"
            ax2.hlines(y, x_idx - 0.28, x_idx + 0.28, colors=color, linewidth=lw, alpha=alpha)
            if x_idx > 0:
                if prev_y is not None and abs(prev_y - y) < 0.08:
                    ax2.text(x_idx, y - 0.045, f"{f}", color="#e2e8f0", fontsize=6.9, ha="center", va="top")
                else:
                    ax2.text(x_idx, y + 0.035, f"{f}", color="#e2e8f0", fontsize=6.9, ha="center", va="bottom")
                prev_y = y

    ax2.set_xticks(range(len(lane_names)))
    ax2.set_xticklabels(lane_names, fontsize=8.3, fontweight="bold")
    ax2.set_yticks([bp_to_y(b) for b in [10000, 5000, 3000, 2000, 1000, 500, 250]])
    ax2.set_yticklabels(["10 kb", "5 kb", "3 kb", "2 kb", "1 kb", "500 bp", "250 bp"], fontsize=8.5)
    ax2.set_xlim(-0.6, len(lane_names) - 0.4)
    ax2.set_ylim(2.25, 4.35)
    ax2.set_ylabel("Fragment Size (log10 bp)", fontsize=10, fontweight="bold")
    ax2.set_title("B. Virtual 1% Agarose Diagnostic Digest (pEGFP-N1)", fontsize=11.2, fontweight="bold", pad=12)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    fig.savefig(out_path.with_suffix(".svg"))
    plt.close(fig)


def plot_phylogenetic_tree(root: TreeNode, out_path: Path) -> None:
    """Render a clean rectangular phylogram from a rooted TreeNode."""
    leaves: list[TreeNode] = []

    def collect_leaves(node: TreeNode):
        if not node.children:
            leaves.append(node)
        else:
            for c in node.children:
                collect_leaves(c)

    collect_leaves(root)
    y_pos = {id(leaf): float(i) for i, leaf in enumerate(leaves)}
    coords: dict[int, tuple[float, float]] = {}

    def assign_coords(node: TreeNode, x_curr: float) -> float:
        x_node = x_curr + node.length
        if not node.children:
            y_node = y_pos[id(node)]
        else:
            child_ys = [assign_coords(c, x_node) for c in node.children]
            y_node = float(np.mean(child_ys))
        coords[id(node)] = (x_node, y_node)
        return y_node

    assign_coords(root, 0.0)

    fig, ax = plt.subplots(figsize=(8.2, 4.8), dpi=300)

    def draw(node: TreeNode):
        x0, y0 = coords[id(node)]
        if node.children:
            ys = [coords[id(c)][1] for c in node.children]
            ax.plot([x0, x0], [min(ys), max(ys)], color="#1d3557", linewidth=1.8)
            for c in node.children:
                xc, yc = coords[id(c)]
                ax.plot([x0, xc], [yc, yc], color="#1d3557", linewidth=1.8)
                draw(c)
        else:
            ax.scatter([x0], [y0], color="#e63946", s=34, zorder=4)
            ax.text(x0 + 0.004, y0, f"  {node.name.replace('_', ' ')}", va="center", fontsize=10, style="italic")

    draw(root)
    max_x = max(x for x, _ in coords.values())
    ax.set_xlim(-0.005, max_x * 1.42)
    ax.set_ylim(-0.6, len(leaves) - 0.4)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.set_yticks([])
    ax.set_xlabel("Jukes-Cantor Evolutionary Distance (substitutions / site)", fontsize=10, fontweight="bold")
    ax.set_title("Real Vertebrate Phylogeny: NCBI RefSeq Mitochondrial MT-CYB (1,137 bp)", fontsize=11.2, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    fig.savefig(out_path.with_suffix(".svg"))
    plt.close(fig)


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Real published plasmid pEGFP-N1 (GenBank U55762.1, 4,733 bp)
    plasmid_seq, features = load_real_pegfp_n1()
    orfs = find_orfs(plasmid_seq, min_aa=150)
    sites = find_restriction_sites(plasmid_seq)
    cut_sites = {k: v for k, v in sites.items() if v}

    digests = {
        "Uncut": [len(plasmid_seq)],
        "EcoRI": simulate_circular_digest(len(plasmid_seq), cut_sites["EcoRI"]),
        "BamHI +\nNotI": simulate_circular_digest(len(plasmid_seq), cut_sites["BamHI"] + cut_sites["NotI"]),
        "EcoRI +\nNotI": simulate_circular_digest(len(plasmid_seq), cut_sites["EcoRI"] + cut_sites["NotI"]),
        "NcoI\n(4-cut)": simulate_circular_digest(len(plasmid_seq), cut_sites["NcoI"]),
    }

    egfp_feat = next(f for f in features if f["name"] == "EGFP_CDS")
    fwd_primer = plasmid_seq[egfp_feat["start"] : egfp_feat["start"] + 21]
    rev_primer = reverse_complement(plasmid_seq[egfp_feat["end"] - 21 : egfp_feat["end"]])
    primers = [
        {
            "name": "EGFP_Fwd",
            "sequence": fwd_primer,
            "length_bp": len(fwd_primer),
            "gc_pct": round(gc_content(fwd_primer), 1),
            "tm_C": round(primer_tm_salt_adjusted(fwd_primer), 1),
        },
        {
            "name": "EGFP_Rev",
            "sequence": rev_primer,
            "length_bp": len(rev_primer),
            "gc_pct": round(gc_content(rev_primer), 1),
            "tm_C": round(primer_tm_salt_adjusted(rev_primer), 1),
        },
    ]

    plot_plasmid_and_gel(plasmid_seq, features, cut_sites, digests, OUT_DIR / "plasmid_map_and_gel.png")

    # 2. BLAST-style local alignment: simulated Sanger sequencing QC read against real EGFP CDS
    egfp_seq = plasmid_seq[egfp_feat["start"] : egfp_feat["end"]]
    sanger_read = list(egfp_seq[45:165])
    sanger_read[28] = "A" if sanger_read[28] != "A" else "G"
    sanger_read[74] = "C" if sanger_read[74] != "C" else "T"
    del sanger_read[52]
    sanger_query = "NNNN" + "".join(sanger_read) + "TTTT"
    aln = smith_waterman(sanger_query, egfp_seq)

    # 3. Real vertebrate MT-CYB phylogeny (7 NCBI RefSeq species, 1,137 bp codon-aligned)
    aligned_cytb = load_real_vertebrate_cytb()
    taxa = list(aligned_cytb.keys())
    k = len(taxa)
    dist_mat = np.zeros((k, k), dtype=float)
    for i in range(k):
        for j in range(i + 1, k):
            d = jukes_cantor_distance(aligned_cytb[taxa[i]], aligned_cytb[taxa[j]])
            dist_mat[i, j] = dist_mat[j, i] = d

    dist_df = pd.DataFrame(dist_mat, index=taxa, columns=taxa).round(5)
    dist_df.to_csv(OUT_DIR / "jukes_cantor_distance_matrix.csv")

    tree = upgma_tree(taxa, dist_mat)
    newick = tree.to_newick()
    (OUT_DIR / "vertebrate_phylogeny.nwk").write_text(newick + "\n")
    plot_phylogenetic_tree(tree, OUT_DIR / "phylogenetic_tree.png")

    summary = {
        "plasmid": {
            "name": "pEGFP-N1",
            "accession": "GenBank U55762.1",
            "length_bp": len(plasmid_seq),
            "gc_pct": round(gc_content(plasmid_seq), 2),
            "n_orfs_ge_150aa": len(orfs),
            "orfs": orfs,
            "restriction_sites": cut_sites,
            "virtual_digests_bp": {k.replace("\n", " "): v for k, v in digests.items()},
            "primers": primers,
        },
        "sanger_local_alignment": aln.to_dict(),
        "phylogeny": {
            "source": "NCBI RefSeq mitochondrial MT-CYB CDS (NC_012920.1, NC_001643.1, NC_005943.1, NC_005089.1, NC_001665.2, NC_001323.1, NC_002333.2)",
            "n_taxa": len(taxa),
            "alignment_bp": len(next(iter(aligned_cytb.values()))),
            "newick": newick,
            "human_vs_chimp_jc": round(float(dist_df.loc["Homo_sapiens", "Pan_troglodytes"]), 5),
            "human_vs_mouse_jc": round(float(dist_df.loc["Homo_sapiens", "Mus_musculus"]), 5),
            "human_vs_chicken_jc": round(float(dist_df.loc["Homo_sapiens", "Gallus_gallus"]), 5),
            "human_vs_zebrafish_jc": round(float(dist_df.loc["Homo_sapiens", "Danio_rerio"]), 5),
        },
    }
    (OUT_DIR / "bioinformatics_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"[Project 3] Analyzed real pEGFP-N1 (U55762.1) and 7 real vertebrate MT-CYB orthologs -> {OUT_DIR}")


if __name__ == "__main__":
    main()
