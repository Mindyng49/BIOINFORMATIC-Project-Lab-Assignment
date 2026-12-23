"""Sequence matching tools for SECB3103 Lab: Sequence Matching.

Pure-Python naive and Boyer-Moore (bad-character rule) implementations.
"""
from __future__ import annotations

import time
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import pandas as pd

DNA = set("ACGTN")
_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def clean_dna(sequence: str) -> str:
    """Return uppercase DNA, removing whitespace and FASTA header lines."""
    lines = [line.strip() for line in str(sequence).splitlines() if not line.lstrip().startswith(">")]
    cleaned = "".join("".join(lines).split()).upper()
    invalid = set(cleaned) - DNA
    if invalid:
        raise ValueError(f"Sequence contains invalid DNA symbols: {', '.join(sorted(invalid))}")
    return cleaned


def revcomp(seq: str) -> str:
    """Reverse-complement a DNA sequence."""
    seq = clean_dna(seq)
    return seq.translate(_COMPLEMENT)[::-1]


def naive(pattern: str, text: str) -> list[int]:
    """Return every (possibly overlapping) exact-match offset."""
    m, n = len(pattern), len(text)
    if not m or m > n:
        return []
    return [i for i in range(n - m + 1) if text[i:i + m] == pattern]


def boyer_moore(pattern: str, text: str) -> list[int]:
    """Boyer-Moore using the bad-character rule; returns all offsets."""
    m, n = len(pattern), len(text)
    if not m or m > n:
        return []
    last = {char: i for i, char in enumerate(pattern)}
    hits = []
    shift = 0
    while shift <= n - m:
        j = m - 1
        while j >= 0 and pattern[j] == text[shift + j]:
            j -= 1
        if j < 0:
            hits.append(shift)
            shift += 1  # retain overlapping matches
        else:
            shift += max(1, j - last.get(text[shift + j], -1))
    return hits


def parse_fastq_text(content: str) -> list[dict[str, str]]:
    """Parse FASTQ records and validate the four-line structure."""
    lines = [line.rstrip("\r\n") for line in content.splitlines()]
    if len(lines) % 4:
        raise ValueError("FASTQ must contain four lines per read; the file is incomplete.")
    reads = []
    for i in range(0, len(lines), 4):
        name, seq, plus, quality = lines[i:i + 4]
        if not name.startswith("@") or not plus.startswith("+"):
            raise ValueError(f"Invalid FASTQ record near line {i + 1}.")
        seq = clean_dna(seq)
        if len(seq) != len(quality):
            raise ValueError(f"Sequence/quality length mismatch in {name}.")
        reads.append({"name": name[1:].strip(), "sequence": seq})
    return reads


def read_fastq(path: str | Path) -> list[dict[str, str]]:
    return parse_fastq_text(Path(path).read_text(encoding="utf-8"))


def fetch_genome(accession: str, email: str = "") -> dict[str, str | int | float]:
    """Fetch a nucleotide FASTA record from NCBI E-utilities."""
    accession = accession.strip()
    if not accession:
        raise ValueError("Enter an NCBI accession.")
    params = {"db": "nuccore", "id": accession, "rettype": "fasta", "retmode": "text"}
    if email.strip():
        params["email"] = email.strip()
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urlencode(params)
    request = Request(url, headers={"User-Agent": "SECB3103-SequenceMatching/1.0"})
    with urlopen(request, timeout=30) as response:
        fasta = response.read().decode("utf-8")
    lines = [line.strip() for line in fasta.splitlines() if line.strip()]
    if not lines or not lines[0].startswith(">"):
        raise ValueError("NCBI did not return a FASTA record. Check the accession and try again.")
    sequence = clean_dna("".join(lines[1:]))
    if not sequence:
        raise ValueError("The returned genome sequence is empty.")
    gc = 100 * (sequence.count("G") + sequence.count("C")) / len(sequence)
    return {"accession": accession, "description": lines[0][1:], "sequence": sequence,
            "length": len(sequence), "gc_content": gc}


def match_reads(reads: list[dict[str, str]], genome: str, algorithm: str) -> tuple[pd.DataFrame, float]:
    """Match each read and its reverse complement; time both strand searches."""
    matcher = naive if algorithm == "Naive" else boyer_moore
    rows = []
    start = time.perf_counter()
    for read in reads:
        forward = matcher(read["sequence"], genome)
        reverse = matcher(revcomp(read["sequence"]), genome)
        if forward and reverse:
            strand, primary_offsets = "Both", forward + reverse
        elif forward:
            strand, primary_offsets = "Forward", forward
        elif reverse:
            strand, primary_offsets = "Reverse", reverse
        else:
            strand, primary_offsets = "No match", []
        all_offsets = forward + reverse
        rows.append({"Read": read["name"], "Strand": strand,
                     "Match count": len(all_offsets),
                     "Offsets (0-based)": ", ".join(map(str, primary_offsets)),
                     "Forward offsets": ", ".join(map(str, forward)),
                     "Reverse offsets": ", ".join(map(str, reverse)),
                     "First offset": primary_offsets[0] if primary_offsets else None,
                     "Sequence": read["sequence"]})
    elapsed = time.perf_counter() - start
    return pd.DataFrame(rows), elapsed


def summarise(results: pd.DataFrame) -> dict[str, int | float]:
    total = len(results)
    both = int((results["Strand"] == "Both").sum())
    forward = int(results["Strand"].isin(["Forward", "Both"]).sum())
    reverse = int(results["Strand"].isin(["Reverse", "Both"]).sum())
    unmatched = int((results["Strand"] == "No match").sum())
    matched = int((results["Strand"] != "No match").sum())
    return {"total": total, "matched": matched, "unmatched": unmatched,
            "forward": forward, "reverse": reverse, "both": both,
            "matched_pct": (100 * matched / total) if total else 0.0,
            "unmatched_pct": (100 * unmatched / total) if total else 0.0}
