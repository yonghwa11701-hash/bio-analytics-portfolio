"""Project 3: Plasmid mapping & restriction digest (SnapGene/Geneious), local alignment (BLAST), and phylogenetics (MEGA)."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from bio_tools import (
    RESTRICTION_ENZYMES,
    TreeNode,
    find_orfs,
    find_restriction_sites,
    gc_content,
    jukes_cantor_distance,
    parse_fasta,
    primer_tm_salt_adjusted,
    simulate_circular_digest,
    smith_waterman,
    upgma_tree,
)

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"
OUT_DIR = BASE_DIR / "outputs"


def build_synthetic_expression_plasmid(seed: int = 2026) -> tuple[str, list[dict]]:
    """Construct a realistic 4,850 bp circular expression plasmid (pBioPort-EGFP) with clean unique restriction sites."""
    rng = np.random.default_rng(seed)

    def safe_random_dna(length: int, gc_prob: float = 0.50) -> str:
        # Avoid accidentally inserting restriction sites or premature stop codons
        bases = ["A", "T", "G", "C"]
        p = [(1 - gc_prob) / 2, (1 - gc_prob) / 2, gc_prob / 2, gc_prob / 2]
        while True:
            seq = "".join(rng.choice(bases, size=length, p=p))
            if all(site not in seq for site, _ in RESTRICTION_ENZYMES.values()):
                return seq

    def make_coding_orf(n_codons: int, gc_prob: float = 0.56) -> str:
        sense_codons = [
            c
            for c in [
                "GCT", "GCC", "GCA", "CGT", "CGC", "AAT", "AAC", "GAT", "GAC",
                "TGT", "TGC", "CAA", "CAG", "GAA", "GAG", "GGT", "GGC", "CAT",
                "CAC", "ATT", "ATC", "CTG", "CTC", "AAA", "AAG", "ATG", "TTT",
                "TTC", "CCT", "CCC", "TCT", "TCC", "ACT", "ACC", "TGG", "TAT",
                "TAC", "GTT", "GTC", "GTG",
            ]
        ]
        while True:
            body = "".join(rng.choice(sense_codons, size=n_codons - 2))
            seq = "ATG" + body + "TAA"
            if all(site not in seq for site, _ in RESTRICTION_ENZYMES.values()):
                return seq

    # Assemble annotated plasmid segments cleanly
    parts: list[tuple[str, str, str]] = [
        ("Spacer_Origin", safe_random_dna(240, 0.48), "#adb5bd"),
        ("pUC_ori", safe_random_dna(580, 0.54), "#457b9d"),
        ("Site_EcoRI", "GAATTC", "#d62828"),
        ("CMV_Promoter", safe_random_dna(540, 0.58), "#2a9d8f"),
        ("Site_BamHI", "GGATCC", "#d62828"),
        ("EGFP_Reporter_CDS", make_coding_orf(240), "#52b788"),  # 720 bp ORF
        ("Site_XhoI", "CTCGAG", "#d62828"),
        ("BGH_PolyA", safe_random_dna(260, 0.44), "#e9c46a"),
        ("Site_HindIII", "AAGCTT", "#d62828"),
        ("Spacer_Backbone", safe_random_dna(760, 0.49), "#adb5bd"),
        ("Site_NotI", "GCGGCCGC", "#d62828"),
        ("AmpR_CDS", make_coding_orf(287), "#f4a261"),  # 861 bp ORF
        ("Site_SalI", "GTCGAC", "#d62828"),
        ("Spacer_End", safe_random_dna(855, 0.50), "#adb5bd"),
    ]

    seq_chunks = []
    features = []
    cursor = 0
    for name, seg, color in parts:
        start = cursor
        end = cursor + len(seg)
        seq_chunks.append(seg)
        if not name.startswith("Spacer") and not name.startswith("Site_"):
            features.append({"name": name, "start": start, "end": end, "color": color})
        cursor = end

    return "".join(seq_chunks), features


def build_homologous_gene_alignment(seed: int = 2026) -> dict[str, str]:
    """Generate a realistic evolutionary tree-structured set of 7 vertebrate homologous coding sequences (600 bp)."""
    rng = np.random.default_rng(seed + 19)
    bases = np.array(["A", "C", "G", "T"])

    def mutate(seq: str, rate: float) -> str:
        arr = list(seq)
        for i in range(len(arr)):
            if rng.random() < rate:
                alts = [b for b in bases if b != arr[i]]
                arr[i] = str(rng.choice(alts))
        return "".join(arr)

    anc_vertebrate = "".join(rng.choice(bases, size=600))
    anc_tetrapod = mutate(anc_vertebrate, 0.08)
    anc_mammal = mutate(anc_tetrapod, 0.07)
    anc_primate = mutate(anc_mammal, 0.05)
    anc_rodent = mutate(anc_mammal, 0.06)

    return {
        "Homo_sapiens": mutate(anc_primate, 0.012),
        "Pan_troglodytes": mutate(anc_primate, 0.013),
        "Macaca_mulatta": mutate(anc_primate, 0.032),
        "Mus_musculus": mutate(anc_rodent, 0.038),
        "Rattus_norvegicus": mutate(anc_rodent, 0.041),
        "Gallus_gallus": mutate(anc_tetrapod, 0.11),
        "Danio_rerio": mutate(anc_vertebrate, 0.16),
    }


def plot_plasmid_and_gel(
    plasmid_seq: str,
    features: list[dict],
    sites: dict[str, list[int]],
    digests: dict[str, list[int]],
    out_path: Path,
) -> None:
    n = len(plasmid_seq)
    fig = plt.figure(figsize=(12.2, 5.6), dpi=300)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1.0])

    # Panel A: Circular Plasmid Map
    ax1 = fig.add_subplot(gs[0], projection="polar")
    ax1.set_theta_zero_location("N")
    ax1.set_theta_direction(-1)
    ax1.set_ylim(0, 1.38)
    ax1.axis("off")

    # Backbone circle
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
            0.66,
            feat["name"].replace("_", "\n"),
            ha="center",
            va="center",
            fontsize=8.2,
            fontweight="bold",
            color="#111111",
        )

    for enz, cuts in sites.items():
        for pos in cuts:
            ang = 2 * np.pi * pos / n
            ax1.plot([ang, ang], [0.95, 1.08], color="#d62828", linewidth=1.3)
            ax1.text(
                ang,
                1.21,
                f"{enz}\n({pos} bp)",
                ha="center",
                va="center",
                fontsize=7.8,
                color="#9d0208",
                fontweight="bold",
            )

    ax1.text(
        0,
        0,
        f"pBioPort-EGFP\n{n:,} bp\nGC: {gc_content(plasmid_seq):.1f}%",
        ha="center",
        va="center",
        fontsize=10.5,
        fontweight="bold",
        color="#1d3557",
    )
    ax1.set_title("A. Circular Plasmid Map & Unique Restriction Sites", fontsize=11.5, fontweight="bold", pad=12)

    # Panel B: Virtual 1% Agarose Gel Electrophoresis
    ax2 = fig.add_subplot(gs[1])
    ax2.set_facecolor("#11131a")

    ladder = [10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 750, 500, 250]
    lanes = {"1 kb\nLadder": ladder}
    lanes.update(digests)
    lane_names = list(lanes.keys())

    # Migration distance inversely proportional to log10(bp)
    def bp_to_y(bp: float) -> float:
        return float(np.log10(max(bp, 100)))

    for x_idx, (lane_label, frags) in enumerate(lanes.items()):
        # Loading well
        ax2.add_patch(plt.Rectangle((x_idx - 0.30, 4.18), 0.60, 0.08, color="#2b2f3a"))
        for f in frags:
            y = bp_to_y(f)
            alpha = 0.95 if x_idx > 0 else 0.75
            lw = 3.2 if f in (3000, 1000) and x_idx == 0 else 2.5
            color = "#80ffdb" if x_idx > 0 else "#cbd5e1"
            ax2.hlines(y, x_idx - 0.28, x_idx + 0.28, colors=color, linewidth=lw, alpha=alpha)
            if x_idx > 0:
                ax2.text(x_idx, y + 0.035, f"{f}", color="#e2e8f0", fontsize=7.0, ha="center", va="bottom")

    ax2.set_xticks(range(len(lane_names)))
    ax2.set_xticklabels(lane_names, fontsize=8.5, fontweight="bold")
    ax2.set_yticks([bp_to_y(b) for b in [10000, 5000, 3000, 2000, 1000, 500, 250]])
    ax2.set_yticklabels(["10 kb", "5 kb", "3 kb", "2 kb", "1 kb", "500 bp", "250 bp"], fontsize=8.5)
    ax2.set_xlim(-0.6, len(lane_names) - 0.4)
    ax2.set_ylim(2.25, 4.35)
    ax2.set_ylabel("Fragment Size (log10 bp)", fontsize=10, fontweight="bold")
    ax2.set_title("B. Virtual 1% Agarose Restriction Digest Gel", fontsize=11.5, fontweight="bold", pad=12)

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

    fig, ax = plt.subplots(figsize=(8.0, 4.8), dpi=300)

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
    ax.set_xlim(-0.005, max_x * 1.38)
    ax.set_ylim(-0.6, len(leaves) - 0.4)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.set_yticks([])
    ax.set_xlabel("Jukes-Cantor Evolutionary Distance (substitutions / site)", fontsize=10, fontweight="bold")
    ax.set_title("UPGMA Phylogram of Vertebrate Homologous Coding Sequences (600 bp)", fontsize=11.5, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    fig.savefig(out_path.with_suffix(".svg"))
    plt.close(fig)


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Plasmid mapping, ORF finding, primer design & virtual restriction digests
    plasmid_seq, features = build_synthetic_expression_plasmid()
    (DATA_DIR / "pBioPort_EGFP.fasta").write_text(f">pBioPort_EGFP_synthetic_{len(plasmid_seq)}bp\n{plasmid_seq}\n")

    orfs = find_orfs(plasmid_seq, min_aa=150)
    sites = find_restriction_sites(plasmid_seq)
    cut_sites = {k: v for k, v in sites.items() if v}

    digests = {
        "Uncut": [len(plasmid_seq)],
        "EcoRI": simulate_circular_digest(len(plasmid_seq), cut_sites["EcoRI"]),
        "BamHI +\nXhoI": simulate_circular_digest(len(plasmid_seq), cut_sites["BamHI"] + cut_sites["XhoI"]),
        "EcoRI +\nHindIII": simulate_circular_digest(len(plasmid_seq), cut_sites["EcoRI"] + cut_sites["HindIII"]),
        "BamHI +\nNotI": simulate_circular_digest(len(plasmid_seq), cut_sites["BamHI"] + cut_sites["NotI"]),
    }

    # Design primers flanking EGFP_Reporter_CDS
    egfp_feat = next(f for f in features if f["name"] == "EGFP_Reporter_CDS")
    fwd_primer = plasmid_seq[egfp_feat["start"] : egfp_feat["start"] + 21]
    rev_primer_region = plasmid_seq[egfp_feat["end"] - 21 : egfp_feat["end"]]
    from bio_tools import reverse_complement
    rev_primer = reverse_complement(rev_primer_region)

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

    # 2. BLAST-style local alignment: Sanger sequencing read (with 2 point mutations + 1 deletion) vs EGFP CDS
    egfp_seq = plasmid_seq[egfp_feat["start"] : egfp_feat["end"]]
    sanger_read = list(egfp_seq[45:165])
    sanger_read[28] = "A" if sanger_read[28] != "A" else "G"
    sanger_read[74] = "C" if sanger_read[74] != "C" else "T"
    del sanger_read[52]
    sanger_query = "NNNN" + "".join(sanger_read) + "TTTT"
    aln = smith_waterman(sanger_query, egfp_seq)

    # 3. MEGA-style Phylogenetic Tree (Jukes-Cantor + UPGMA)
    homologs = build_homologous_gene_alignment()
    fasta_str = "\n".join(f">{k}\n{v}" for k, v in homologs.items()) + "\n"
    (DATA_DIR / "vertebrate_homologs.fasta").write_text(fasta_str)
    parsed = parse_fasta(fasta_str)

    taxa = list(parsed.keys())
    k = len(taxa)
    dist_mat = np.zeros((k, k), dtype=float)
    for i in range(k):
        for j in range(i + 1, k):
            d = jukes_cantor_distance(parsed[taxa[i]], parsed[taxa[j]])
            dist_mat[i, j] = dist_mat[j, i] = d

    dist_df = pd.DataFrame(dist_mat, index=taxa, columns=taxa).round(5)
    dist_df.to_csv(OUT_DIR / "jukes_cantor_distance_matrix.csv")

    tree = upgma_tree(taxa, dist_mat)
    newick = tree.to_newick()
    (OUT_DIR / "vertebrate_phylogeny.nwk").write_text(newick + "\n")
    plot_phylogenetic_tree(tree, OUT_DIR / "phylogenetic_tree.png")

    summary = {
        "plasmid": {
            "name": "pBioPort-EGFP",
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
            "n_taxa": len(taxa),
            "alignment_bp": len(next(iter(parsed.values()))),
            "newick": newick,
            "human_vs_chimp_jc": round(float(dist_df.loc["Homo_sapiens", "Pan_troglodytes"]), 5),
            "human_vs_zebrafish_jc": round(float(dist_df.loc["Homo_sapiens", "Danio_rerio"]), 5),
        },
    }
    (OUT_DIR / "bioinformatics_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"[Project 3] Wrote plasmid map, virtual gel, alignment, and phylogeny to {OUT_DIR}")


if __name__ == "__main__":
    main()
