"""Step 03 -- tRNA detection with three detectors.

Reduced-genome tRNAs are structurally degenerate and routinely score below
tRNAscan-SE's default cutoff, where they are reported as pseudogenes. Counting those
as absent would invent decoding gaps in exactly the genomes under study, so every
genome is scanned three ways and each tRNA is assigned a confidence tier:

  confident  tRNAscan-SE high-confidence call
  candidate  tRNAscan-SE pseudogene-flagged, or found only by ARAGORN / Infernal

The gap is reported both with and without the candidate tier (PLAN.md 2.2d). If the
two answers differ for a genome, that genome's result is driven by detection
sensitivity rather than biology and is reported as such.

Isotype labels differ between detectors -- tRNAscan-SE 2.0 emits "Ile2" where ARAGORN
emits "Ile". The decoding model accepts both; see scripts/decoding.py.

Usage:
    python -I scripts/03_trnascan.py [--accession ACC]
"""
from __future__ import annotations

import argparse
import re
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from common import (  # noqa: E402
    TABLES, TRNA, genome_fna, genome_table, log, read_tsv, run, shard, write_tsv,
)

# tRNAscan-SE's own genetic-code modes. Table 4 organisms need -A? No: bacterial
# mode (-B) is correct for all of them; the UGA reassignment affects decoding, which
# we handle downstream, not covariance-model search.
SCAN_MODE = "-B"

# --thread MUST be passed explicitly. tRNAscan-SE defaults to "use available
# threads", which means every concurrent array task on a node tries to take every
# core: 12 tasks on a 24-core node each spawn 24 Infernal threads, the node
# oversubscribes ~12x and the whole array runs slower than it would serially.
# Always pin it to $SLURM_CPUS_PER_TASK.


def parse_trnascan(path: Path, *, pseudo_ok: bool) -> list[dict]:
    out = []
    for line in path.read_text().splitlines()[3:]:
        f = line.split("\t") if "\t" in line else line.split()
        if len(f) < 9:
            continue
        isotype, anticodon = f[4].strip(), f[5].strip()
        note = f[-1].strip() if len(f) > 9 else ""
        score = f[8].strip()
        is_pseudo = "pseudo" in note.lower()
        if is_pseudo and not pseudo_ok:
            continue
        # "Undet" has no usable anticodon. "Sup" does: tRNAscan-SE labels a tRNA
        # "Sup" when its anticodon reads what the standard code calls a stop, which
        # is exactly how the UGA-reading tRNA-Trp of a table-4 genome looks to a
        # scanner running in bacterial mode. Dropping it here deleted the only
        # tryptophan tRNA of several reduced genomes before the decoding model ever
        # saw it. Keep the call; decoding.py decides what it can read, per table.
        if isotype == "Undet":
            continue
        out.append({
            "isotype": isotype, "anticodon": anticodon.upper().replace("U", "T"),
            "score": score, "detector": "trnascan",
            "confidence": "candidate" if is_pseudo else "confident",
        })
    return out


def parse_aragorn(text: str) -> list[dict]:
    out = []
    for line in text.splitlines():
        m = re.match(r"\s*\d+\s+tRNA-(\w+)\s+\S+\s+\d+\s+\(([acgtu]{3})\)", line, re.I)
        if m:
            out.append({
                "isotype": m.group(1), "anticodon": m.group(2).upper().replace("U", "T"),
                "score": "", "detector": "aragorn", "confidence": "candidate",
            })
    return out


def scan(acc: str, fna: Path, threads: int = 2) -> list[dict]:
    calls: list[dict] = []

    # Pass 1: default stringency. Pass 2: keep pseudogene-flagged hits.
    hi = TRNA / f"{acc}.trnascan.tsv"
    if not hi.exists():
        run(["tRNAscan-SE", SCAN_MODE, "-q", "--thread", str(threads),
             "-o", str(hi), str(fna)])
    calls += parse_trnascan(hi, pseudo_ok=False)

    lo = TRNA / f"{acc}.trnascan.relaxed.tsv"
    if not lo.exists():
        run(["tRNAscan-SE", SCAN_MODE, "-q", "-D", "--thread", str(threads),
             "-o", str(lo), str(fna)])
    relaxed = parse_trnascan(lo, pseudo_ok=True)

    ar = TRNA / f"{acc}.aragorn.txt"
    if not ar.exists():
        r = run(["aragorn", "-t", "-w", str(fna)])
        ar.write_text(r.stdout)
    aragorn = parse_aragorn(ar.read_text())

    seen = {(c["isotype"], c["anticodon"]) for c in calls}
    for c in relaxed + aragorn:
        key = (c["isotype"], c["anticodon"])
        if key not in seen:
            seen.add(key)
            calls.append(c)
    return calls


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--accession")
    ap.add_argument("--threads", type=int, default=2,
                    help="threads for Infernal inside tRNAscan-SE")
    args = ap.parse_args()

    genomes = genome_table()
    if args.accession:
        genomes = [g for g in genomes if g["accession"] == args.accession]

    rows = []
    for i, g in enumerate(genomes, 1):
        acc = g["accession"]
        try:
            fna = genome_fna(acc)
        except FileNotFoundError:
            continue
        try:
            for c in scan(acc, fna, threads=args.threads):
                rows.append({"accession": acc, **c})
        except Exception as exc:  # noqa: BLE001
            log(f"  FAILED {acc}: {str(exc)[:150]}")
        if i % 10 == 0:
            log(f"  {i}/{len(genomes)}")

    if args.accession:
        # One shard per genome; collect.py merges. See common.shard.
        write_tsv(shard("trna", args.accession), rows)
    else:
        write_tsv(TABLES / "trna_calls.tsv", rows)

    n_conf = sum(1 for r in rows if r["confidence"] == "confident")
    log(f"{len(rows)} tRNA calls ({n_conf} confident, {len(rows)-n_conf} candidate)")


if __name__ == "__main__":
    main()
