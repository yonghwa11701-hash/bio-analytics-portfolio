"""Fetch public-domain / open-access real biological benchmark datasets from NCBI, scikit-image, and PeerJ."""

from __future__ import annotations

from pathlib import Path
import re
import time
import urllib.request

ROOT = Path(__file__).resolve().parent.parent


def download(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": "bio-analytics-portfolio/1.0"})
    with urllib.request.urlopen(req, timeout=45) as resp:
        data = resp.read()
    if len(data) < 50:
        raise RuntimeError(f"Downloaded file too small ({len(data)} bytes) from {url}")
    dest.write_bytes(data)
    print(f"Downloaded {dest.relative_to(ROOT)} ({len(data):,} bytes)")


def fetch_text(url: str) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "bio-analytics-portfolio/1.0"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return resp.read().decode("utf-8")


def main() -> None:
    # 1. Real RT-qPCR dataset (Ahmed & Kim 2018 PeerJ / Livak & Schmittgen 2001 c-myc & GAPDH Ct)
    qpcr_dest = ROOT / "01-assay-stats-and-prism-plots/data/real_qpcr_ct1_ahmed2018.csv"
    if not qpcr_dest.exists():
        download(
            "https://raw.githubusercontent.com/MahShaaban/pcr/master/inst/extdata/ct1.csv",
            qpcr_dest,
        )

    # 2. Real mammalian expression plasmid pEGFP-N1 (GenBank U55762.1, 4,733 bp)
    plasmid_dest = ROOT / "03-sequence-plasmid-and-phylogeny/data/pEGFP_N1_U55762.fasta"
    if not plasmid_dest.exists():
        pegfp = fetch_text(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
            "?db=nuccore&id=U55762.1&rettype=fasta&retmode=text"
        ).strip()
        plasmid_dest.write_text(pegfp + "\n")
        print(f"Saved {plasmid_dest.relative_to(ROOT)}")
        time.sleep(0.7)

    # 3. Real vertebrate mitochondrial Cytochrome b (CYTB) coding sequences (1 batch NCBI call via fasta_cds_na)
    species_by_acc = {
        "NC_012920.1": "Homo_sapiens",
        "NC_001643.1": "Pan_troglodytes",
        "NC_005943.1": "Macaca_mulatta",
        "NC_005089.1": "Mus_musculus",
        "NC_001665.2": "Rattus_norvegicus",
        "NC_001323.1": "Gallus_gallus",
        "NC_002333.2": "Danio_rerio",
    }
    acc_list = ",".join(species_by_acc.keys())
    cds_text = fetch_text(
        f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        f"?db=nuccore&id={acc_list}&rettype=fasta_cds_na&retmode=text"
    )

    found: dict[str, str] = {}
    cur_header = ""
    cur_chunks: list[str] = []

    def flush_record(hdr: str, chunks: list[str]) -> None:
        if not hdr:
            return
        if re.search(r"\[gene=(?:MT-)?CYTB\]", hdr, flags=re.IGNORECASE) or "cytochrome b" in hdr.lower():
            for acc, sp in species_by_acc.items():
                if acc in hdr:
                    seq = "".join(chunks).upper()
                    # Trim to exact conserved 1,140 bp coding length (380 codons) for gap-free codon alignment
                    found[sp] = seq[:1140]
                    break

    for line in cds_text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            flush_record(cur_header, cur_chunks)
            cur_header = line
            cur_chunks = []
        else:
            cur_chunks.append(line)
    flush_record(cur_header, cur_chunks)

    if len(found) < 5:
        raise RuntimeError(f"Expected >=5 CYTB CDS records, got {len(found)}: {list(found.keys())}")

    fasta_lines = [f">{sp}|{acc}\n{found[sp]}" for acc, sp in species_by_acc.items() if sp in found]
    out_cytb = ROOT / "03-sequence-plasmid-and-phylogeny/data/real_vertebrate_cytb.fasta"
    out_cytb.write_text("\n".join(fasta_lines) + "\n")
    print(f"Saved {out_cytb.relative_to(ROOT)} ({len(found)} real vertebrate CYTB sequences, each 1,140 bp)")

    # 4. Real fluorescence microscopy of human cells undergoing mitosis (Moffat et al. 2006 Cell, CC-0)
    mitosis_dest = ROOT / "04-microscopy-cell-segmentation/data/real_human_mitosis_moffat.tif"
    if not mitosis_dest.exists():
        download(
            "https://gitlab.com/scikit-image/data/-/raw/2cdc5ce89b334d28f06a58c9f0ca21aa6992a5ba/AS_09125_050116030001_D03f00d0.tif",
            mitosis_dest,
        )
        import hashlib
        digest = hashlib.sha256(mitosis_dest.read_bytes()).hexdigest()
        expected = "2751ba667c4067c5d30817cff004aa06f6f6287f1cdbb5b8c9c6a500308cb456"
        if digest != expected:
            raise RuntimeError(f"SHA-256 mismatch for mitosis.tif: {digest} != {expected}")
        print(f"Verified SHA-256 for {mitosis_dest.name}: {digest[:16]}...")


if __name__ == "__main__":
    main()
