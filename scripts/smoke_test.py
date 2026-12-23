"""End-to-end smoke test: tRNA set + codon usage + gene calls -> gap report.

Deliberately uses the submitted annotation for gene presence (the real pipeline uses
HMMs against uniformly re-called CDS -- see PLAN.md 2.2i). The point here is to prove
the chain runs and that the controls behave.

Usage:
    python -I scripts/smoke_test.py <genome.fna> <cds.fna> <genomic.gff> <label> <table>
"""
from __future__ import annotations

import re
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from decoding import charging_gap, gap_report, sense_codons  # noqa: E402


def run_trnascan(genome: Path) -> list[tuple[str, str]]:
    """Bacterial mode. Returns (isotype, anticodon) pairs."""
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "trna.out"
        subprocess.run(
            ["tRNAscan-SE", "-B", "-q", "-o", str(out), str(genome)],
            check=True,
            capture_output=True,
        )
        trnas = []
        for line in out.read_text().splitlines()[3:]:
            f = line.split()
            if len(f) < 6:
                continue
            isotype, anticodon = f[4], f[5]
            if isotype == "Undet":
                continue
            trnas.append((isotype, anticodon))
        return trnas


def count_codons(cds: Path, table: int) -> Counter:
    valid = set(sense_codons(table))
    counts: Counter = Counter()
    seq_parts: list[str] = []

    def flush():
        s = "".join(seq_parts).upper().replace("U", "T")
        for i in range(0, len(s) - 2, 3):
            c = s[i : i + 3]
            if c in valid:
                counts[c] += 1

    for line in cds.read_text().splitlines():
        if line.startswith(">"):
            flush()
            seq_parts.clear()
        else:
            seq_parts.append(line.strip())
    flush()
    return counts


def genes_from_gff(gff: Path) -> set[str]:
    text = gff.read_text()
    return set(re.findall(r"(?:;|\t)gene=([A-Za-z][A-Za-z0-9_]*)", text))


def main() -> None:
    genome, cds, gff, label, table = sys.argv[1:6]
    table = int(table)

    trnas = run_trnascan(Path(genome))
    counts = count_codons(Path(cds), table)
    genes = genes_from_gff(Path(gff))

    rep = gap_report(counts, trnas, table=table, enzymes=genes)
    chg = charging_gap(genes)

    anticodons = sorted({f"{i}-{a}" for i, a in trnas})
    print(f"\n{'=' * 72}\n{label}  (translation table {table})\n{'=' * 72}")
    print(f"  tRNA genes detected   : {len(trnas)}  ({len(anticodons)} unique isoacceptors)")
    print(f"  CDS codons counted    : {sum(counts.values()):,}")
    print(f"  sense codons in use   : {rep['permissive']['codons_used']}")
    print(f"  L1 hard gap (PERMISS) : {rep['hard_gap']:.4f}"
          f"   [{rep['permissive']['codons_undecodable']} codons]")
    print(f"  L1 strict gap         : {rep['strict']['weighted_gap']:.4f}"
          f"   [{rep['strict']['codons_undecodable']} codons]")
    if rep["permissive"]["undecodable_codons"]:
        print(f"  undecodable           : {' '.join(rep['permissive']['undecodable_codons'])}")
    print(f"  L2 charging gap       : {chg['charging_gap']:.3f}"
          f"   missing: {', '.join(chg['aa_uncharged']) or 'none'}")
    print(f"  GatCAB route present  : {chg['indirect_route_used']}")
    for layer, members in (
        ("L3 modification", ["tadA", "tilS", "mnmA", "mnmE", "mnmG", "trmD", "tsaD", "miaA", "tgt"]),
        ("L4 maturation  ", ["rnpA", "rnpB", "rnz", "elaC", "cca", "pth", "smpB", "ssrA"]),
    ):
        present = [g for g in members if g in genes]
        absent = [g for g in members if g not in genes]
        print(f"  {layer}      : {len(present)}/{len(members)} present"
              f"   absent: {', '.join(absent) or 'none'}")


if __name__ == "__main__":
    main()
