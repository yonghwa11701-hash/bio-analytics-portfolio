"""Pure-Python bioinformatics algorithms: Smith-Waterman alignment, plasmid mapping, restriction digest, and NJ phylogenetics."""

from __future__ import annotations

from dataclasses import asdict, dataclass
import math
from typing import Any

import numpy as np

CODON_TABLE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

RESTRICTION_ENZYMES: dict[str, tuple[str, int]] = {
    # enzyme: (recognition_site, 5'-cut_offset)
    "EcoRI": ("GAATTC", 1),
    "BamHI": ("GGATCC", 1),
    "HindIII": ("AAGCTT", 1),
    "NotI": ("GCGGCCGC", 2),
    "XhoI": ("CTCGAG", 1),
    "SalI": ("GTCGAC", 1),
    "KpnI": ("GGTACC", 5),
    "NcoI": ("CCATGG", 1),
    "SacI": ("GAGCTC", 5),
    "SpeI": ("ACTAGT", 1),
}

_COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def gc_content(seq: str) -> float:
    s = seq.upper()
    if not s:
        return 0.0
    gc = s.count("G") + s.count("C")
    return 100.0 * gc / len(s)


def primer_tm_salt_adjusted(primer: str, na_mM: float = 50.0) -> float:
    """Estimate primer melting temperature (Tm, deg C) using standard salt-adjusted GC formula."""
    s = primer.upper()
    n = len(s)
    if n == 0:
        return 0.0
    gc_pct = gc_content(s)
    na_M = na_mM / 1000.0
    if n < 14:
        return float(2 * (s.count("A") + s.count("T")) + 4 * (s.count("G") + s.count("C")))
    return float(81.5 + 16.6 * math.log10(na_M) + 0.41 * gc_pct - 675.0 / n)


def translate_dna(seq: str) -> str:
    s = seq.upper()
    aa = []
    for i in range(0, len(s) - 2, 3):
        aa.append(CODON_TABLE.get(s[i : i + 3], "X"))
    return "".join(aa)


def parse_fasta(text: str) -> dict[str, str]:
    records: dict[str, str] = {}
    header: str | None = None
    chunks: list[str] = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records[header] = "".join(chunks).upper()
            header = line[1:].strip()
            chunks = []
        else:
            chunks.append(line)
    if header is not None:
        records[header] = "".join(chunks).upper()
    return records


def find_orfs(seq: str, min_aa: int = 80) -> list[dict[str, Any]]:
    """Find open reading frames (ATG ... stop codon) on both + and - strands."""
    s = seq.upper()
    n = len(s)
    stops = {"TAA", "TAG", "TGA"}
    orfs: list[dict[str, Any]] = []

    for strand, strand_seq in [("+", s), ("-", reverse_complement(s))]:
        for frame in range(3):
            i = frame
            while i <= n - 3:
                codon = strand_seq[i : i + 3]
                if codon == "ATG":
                    j = i + 3
                    while j <= n - 3:
                        if strand_seq[j : j + 3] in stops:
                            aa_len = (j - i) // 3
                            if aa_len >= min_aa:
                                start_bp = i if strand == "+" else n - (j + 3)
                                end_bp = (j + 3) if strand == "+" else n - i
                                orfs.append(
                                    {
                                        "strand": strand,
                                        "frame": frame + 1,
                                        "start_bp": int(start_bp),
                                        "end_bp": int(end_bp),
                                        "length_bp": int(j + 3 - i),
                                        "length_aa": int(aa_len),
                                        "protein_prefix": translate_dna(strand_seq[i : j])[:12] + "...",
                                    }
                                )
                            i = j + 3
                            break
                        j += 3
                    else:
                        i += 3
                else:
                    i += 3
    orfs.sort(key=lambda r: r["length_bp"], reverse=True)
    return orfs


def find_restriction_sites(seq: str, enzymes: dict[str, tuple[str, int]] | None = None) -> dict[str, list[int]]:
    """Return 0-based cut positions on a circular DNA sequence (scans both strands for non-palindromic sites)."""
    enzymes = enzymes or RESTRICTION_ENZYMES
    s = seq.upper()
    n = len(s)
    if n == 0:
        return {name: [] for name in enzymes}
    max_site = max(len(site) for site, _ in enzymes.values())
    # Wrap prefix to catch sites spanning the circular origin
    extended = s + s[: max_site - 1]
    hits: dict[str, list[int]] = {}
    for name, (site, offset) in enzymes.items():
        site_u = site.upper()
        positions: list[int] = []
        # Plus strand scan
        start = 0
        while True:
            idx = extended.find(site_u, start)
            if idx == -1 or idx >= n:
                break
            positions.append((idx + offset) % n)
            start = idx + 1
        # Minus strand scan for asymmetric / Type IIS enzymes (e.g., BsaI)
        rc_site = reverse_complement(site_u)
        if rc_site != site_u:
            start = 0
            while True:
                idx = extended.find(rc_site, start)
                if idx == -1 or idx >= n:
                    break
                positions.append((idx + len(site_u) - offset) % n)
                start = idx + 1
        hits[name] = sorted(set(positions))
    return hits


def simulate_circular_digest(seq_len: int, cut_positions: list[int]) -> list[int]:
    """Compute sorted fragment lengths (bp, descending) from a circular plasmid digest."""
    if not cut_positions:
        return [seq_len]
    cuts = sorted(set(p % seq_len for p in cut_positions))
    if len(cuts) == 1:
        return [seq_len]
    frags = [cuts[i + 1] - cuts[i] for i in range(len(cuts) - 1)]
    frags.append((seq_len - cuts[-1]) + cuts[0])
    return sorted(frags, reverse=True)


@dataclass
class LocalAlignment:
    score: int
    identity_pct: float
    aligned_length: int
    query_start: int
    query_end: int
    subject_start: int
    subject_end: int
    aligned_query: str
    midline: str
    aligned_subject: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def smith_waterman(
    query: str,
    subject: str,
    match: int = 2,
    mismatch: int = -1,
    gap: int = -2,
) -> LocalAlignment:
    """Local pairwise sequence alignment (Smith-Waterman, BLAST-style core algorithm)."""
    q = query.upper()
    s = subject.upper()
    m, n = len(q), len(s)
    H = np.zeros((m + 1, n + 1), dtype=np.int32)
    bt = np.zeros((m + 1, n + 1), dtype=np.int8)  # 1=diag, 2=up, 3=left

    best_score = 0
    best_pos = (0, 0)

    for i in range(1, m + 1):
        qi = q[i - 1]
        for j in range(1, n + 1):
            diag = H[i - 1, j - 1] + (match if qi == s[j - 1] else mismatch)
            up = H[i - 1, j] + gap
            left = H[i, j - 1] + gap
            val = max(0, diag, up, left)
            H[i, j] = val
            if val == 0:
                bt[i, j] = 0
            elif val == diag:
                bt[i, j] = 1
            elif val == up:
                bt[i, j] = 2
            else:
                bt[i, j] = 3
            if val > best_score:
                best_score = int(val)
                best_pos = (i, j)

    if best_score == 0:
        return LocalAlignment(
            score=0,
            identity_pct=0.0,
            aligned_length=0,
            query_start=0,
            query_end=0,
            subject_start=0,
            subject_end=0,
            aligned_query="",
            midline="",
            aligned_subject="",
        )

    i, j = best_pos
    q_end, s_end = i, j
    aq: list[str] = []
    asub: list[str] = []
    mid: list[str] = []

    while i > 0 and j > 0 and H[i, j] > 0:
        move = bt[i, j]
        if move == 1:
            aq.append(q[i - 1])
            asub.append(s[j - 1])
            mid.append("|" if q[i - 1] == s[j - 1] else ".")
            i -= 1
            j -= 1
        elif move == 2:
            aq.append(q[i - 1])
            asub.append("-")
            mid.append(" ")
            i -= 1
        elif move == 3:
            aq.append("-")
            asub.append(s[j - 1])
            mid.append(" ")
            j -= 1
        else:
            break

    aq_s = "".join(reversed(aq))
    asub_s = "".join(reversed(asub))
    mid_s = "".join(reversed(mid))
    matches = sum(1 for c in mid_s if c == "|")
    aln_len = len(aq_s)
    ident = (100.0 * matches / aln_len) if aln_len > 0 else 0.0

    return LocalAlignment(
        score=best_score,
        identity_pct=round(ident, 2),
        aligned_length=aln_len,
        query_start=i + 1,
        query_end=q_end,
        subject_start=j + 1,
        subject_end=s_end,
        aligned_query=aq_s,
        midline=mid_s,
        aligned_subject=asub_s,
    )


def jukes_cantor_distance(seq1: str, seq2: str) -> float:
    """Compute Jukes-Cantor (1969) corrected evolutionary nucleotide distance between equal-length aligned sequences."""
    s1, s2 = seq1.upper(), seq2.upper()
    if len(s1) != len(s2):
        raise ValueError(f"Aligned sequences must have equal length ({len(s1)} != {len(s2)}).")
    valid = [(a, b) for a, b in zip(s1, s2) if a in "ACGT" and b in "ACGT"]
    if not valid:
        return 0.0
    p = sum(1 for a, b in valid if a != b) / len(valid)
    if p == 0.0:
        return 0.0
    p = min(p, 0.749)
    return float(-0.75 * math.log(1.0 - (4.0 / 3.0) * p))


@dataclass
class TreeNode:
    name: str
    length: float = 0.0
    children: list["TreeNode"] | None = None

    def to_newick(self, is_root: bool = True) -> str:
        if not self.children:
            return f"{self.name}:{self.length:.5f};" if is_root else f"{self.name}:{self.length:.5f}"
        inner = ",".join(c.to_newick(is_root=False) for c in self.children)
        if is_root:
            return f"({inner});"
        return f"({inner}):{self.length:.5f}"


def upgma_tree(labels: list[str], dist_matrix: np.ndarray) -> TreeNode:
    """Build a rooted ultrametric phylogenetic tree (UPGMA) from a symmetric non-negative distance matrix."""
    n = len(labels)
    if n == 0:
        raise ValueError("Cannot build a phylogenetic tree with 0 taxa.")
    dm = np.asarray(dist_matrix, dtype=float)
    if dm.shape != (n, n):
        raise ValueError(f"Distance matrix shape {dm.shape} does not match {n} taxa.")
    if np.any(dm < 0) or not np.allclose(dm, dm.T, atol=1e-9):
        raise ValueError("Distance matrix must be symmetric and non-negative.")
    clusters: dict[int, tuple[TreeNode, int, float]] = {
        i: (TreeNode(name=labels[i]), 1, 0.0) for i in range(n)
    }
    dists: dict[tuple[int, int], float] = {}
    for i in range(n):
        for j in range(i + 1, n):
            dists[(i, j)] = float(dist_matrix[i, j])

    next_id = n
    while len(clusters) > 1:
        active = sorted(clusters.keys())
        best_pair = min(
            ((i, j) for idx, i in enumerate(active) for j in active[idx + 1 :]),
            key=lambda pair: dists[pair],
        )
        i, j = best_pair
        d_ij = dists[(i, j)]
        height = d_ij / 2.0

        node_i, size_i, h_i = clusters[i]
        node_j, size_j, h_j = clusters[j]
        node_i.length = max(0.0, height - h_i)
        node_j.length = max(0.0, height - h_j)
        merged = TreeNode(name=f"Node_{next_id}", children=[node_i, node_j])
        new_size = size_i + size_j

        for k in active:
            if k in (i, j):
                continue
            d_ik = dists[(min(i, k), max(i, k))]
            d_jk = dists[(min(j, k), max(j, k))]
            dists[(k, next_id)] = (d_ik * size_i + d_jk * size_j) / new_size

        del clusters[i]
        del clusters[j]
        clusters[next_id] = (merged, new_size, height)
        next_id += 1

    root, _, _ = next(iter(clusters.values()))
    return root
