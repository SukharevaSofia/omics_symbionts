"""Merge per-genome shards into the joint tables.

Run once after the per-genome SLURM array finishes. The array tasks each write
`results/shards/<kind>/<accession>.tsv` rather than appending to a shared table,
because concurrent read-modify-write of one file loses rows silently (see
common.shard).

Also reports which genomes are missing a shard. An array task that died -- node
failure, walltime, out of memory -- leaves no shard and no error anywhere else, so
without this check the analysis quietly runs on a subset and every per-tier mean is
computed over whatever happened to survive.

Usage:
    python -I scripts/collect.py [--strict]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from common import (  # noqa: E402
    SHARDS, TABLES, genome_table, log, merge_shards, write_tsv,
)

KINDS = {
    "annotation": "annotation_stats.tsv",
    "trna": "trna_calls.tsv",
    "genes": "gene_calls.tsv",
    "codons": "codon_counts.tsv",
}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--strict", action="store_true",
                    help="exit non-zero if any genome is missing a shard")
    args = ap.parse_args()

    expected = {g["accession"] for g in genome_table()}
    incomplete = False

    for kind, table in KINDS.items():
        rows = merge_shards(kind)
        if not rows:
            log(f"{kind:11} no shards found -- step not run yet?")
            continue
        write_tsv(TABLES / table, rows)

        got = {p.stem for p in (SHARDS / kind).glob("*.tsv")}
        missing = sorted(expected - got)
        log(f"{kind:11} {len(got)}/{len(expected)} genomes, {len(rows)} rows")
        if missing:
            incomplete = True
            log(f"  MISSING {len(missing)}: {missing[:8]}"
                f"{' ...' if len(missing) > 8 else ''}")
            (TABLES / f"missing_{kind}.txt").write_text("\n".join(missing) + "\n")

    if incomplete:
        log("\nSome genomes have no shard. Re-run those array indices before "
            "scoring -- a silently truncated dataset changes every per-tier mean.")
        if args.strict:
            sys.exit(1)
    else:
        log("\nall genomes present in every shard set")


if __name__ == "__main__":
    main()
