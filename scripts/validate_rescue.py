"""Validation of PLAN.md 1.5(i): sequence-based detection recovers genes that
symbol-based detection calls absent.

Pulls aaRS CDS from a reference genome's annotated CDS file by gene symbol,
translates them, and tblastn's them against a target assembly. A hit means the
target encodes that gene regardless of what its own annotation says.

This is the rescue step of the pipeline in miniature (PLAN.md 2.2c).

Usage:
    python -I scripts/validate_rescue.py <ref_cds.fna> <target_genomic.fna> <label>
"""
from __future__ import annotations

import re
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from decoding import translation_map  # noqa: E402

AARS = [
    "alaS", "argS", "asnS", "aspS", "cysS", "glnS", "gltX", "glyQ", "glyS",
    "hisS", "ileS", "leuS", "lysS", "metG", "pheS", "pheT", "proS", "serS",
    "thrS", "trpS", "tyrS", "valS",
]


def extract_by_symbol(cds_fna: Path, symbols: list[str]) -> dict[str, str]:
    """Reference genome is well annotated, so symbols are reliable *there*."""
    wanted = set(symbols)
    found: dict[str, str] = {}
    sym: str | None = None
    parts: list[str] = []

    def flush():
        if sym and sym not in found:
            found[sym] = "".join(parts)

    for line in cds_fna.read_text().splitlines():
        if line.startswith(">"):
            flush()
            parts.clear()
            m = re.search(r"\[gene=([^\]]+)\]", line)
            g = m.group(1) if m else None
            sym = g if g in wanted else None
        elif sym:
            parts.append(line.strip())
    flush()
    return found


def translate(nt: str, table: int = 11) -> str:
    codons = translation_map(table)
    nt = nt.upper().replace("U", "T")
    aa = [codons.get(nt[i : i + 3], "X") for i in range(0, len(nt) - 2, 3)]
    return "".join(aa).rstrip("*")


def main() -> None:
    ref_cds, target, label = sys.argv[1:4]
    genes = extract_by_symbol(Path(ref_cds), AARS)

    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        qfa = tdp / "query.faa"
        qfa.write_text(
            "".join(f">{g}\n{translate(s)}\n" for g, s in sorted(genes.items()))
        )
        db = tdp / "target.fna"
        db.write_text(Path(target).read_text())
        subprocess.run(
            ["makeblastdb", "-in", str(db), "-dbtype", "nucl"],
            check=True, capture_output=True,
        )
        res = subprocess.run(
            ["tblastn", "-query", str(qfa), "-db", str(db),
             "-outfmt", "6 qseqid pident length evalue bitscore",
             "-evalue", "1e-5", "-max_target_seqs", "5", "-seg", "no"],
            check=True, capture_output=True, text=True,
        )

    best: dict[str, tuple[float, int, float]] = {}
    for line in res.stdout.splitlines():
        q, pid, ln, ev, bs = line.split("\t")
        cur = best.get(q)
        if cur is None or float(bs) > cur[2]:
            best[q] = (float(pid), int(ln), float(bs))

    print(f"\n{label}: tblastn of {len(genes)} reference aaRS")
    print(f"{'gene':8} {'hit':>5} {'%id':>6} {'alnlen':>7} {'bits':>7}")
    hits = 0
    for g in AARS:
        if g not in genes:
            continue
        if g in best:
            pid, ln, bs = best[g]
            hits += 1
            print(f"{g:8} {'YES':>5} {pid:6.1f} {ln:7d} {bs:7.0f}")
        else:
            print(f"{g:8} {'-':>5}")
    print(f"\n  {hits}/{len(genes)} reference aaRS have a detectable homolog.")


if __name__ == "__main__":
    main()
