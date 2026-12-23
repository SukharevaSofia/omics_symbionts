#!/usr/bin/env python3
"""Fetch exactly the assemblies of the recorded cohort.

Step 00 samples from NCBI's *current* assembly summaries, which change daily, so
running it again gives a slightly different cohort. This reads the recorded table
instead, writes it where the pipeline expects it and downloads those accessions.
Tiers E and G are synthetic and are rebuilt by build_tier_e.py / build_tier_g.py.

Usage:
    python -I scripts/fetch_exact.py [--table published/tables/genome_tiers.tsv] [--list]
"""
from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from common import TABLES, log, read_tsv, write_tsv  # noqa: E402

SYNTHETIC = {"E", "G"}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    published = HERE.parent / "published" / "tables" / "genome_tiers.tsv"
    ap.add_argument("--table", default=str(published if published.exists()
                                            else HERE.parent / "results" / "tables" / "genome_tiers.tsv"))
    ap.add_argument("--list", action="store_true", help="print the accessions and stop")
    args = ap.parse_args()

    rows = [r for r in read_tsv(Path(args.table)) if r["tier"] not in SYNTHETIC]
    if args.list:
        print("\n".join(r["accession"] for r in rows))
        return

    spec = importlib.util.spec_from_file_location("fetch", HERE / "00_fetch_genomes.py")
    fetch = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fetch)

    TABLES.mkdir(parents=True, exist_ok=True)
    write_tsv(TABLES / "genome_tiers.tsv", rows)
    failed = []
    for i, r in enumerate(rows, 1):
        try:
            fetch.download_genome(r["accession"])
        except Exception as exc:  # report every failure, then exit non-zero
            failed.append(r["accession"])
            log(f"FAILED {r['accession']}: {str(exc)[:200]}")
        if i % 50 == 0:
            log(f"{i}/{len(rows)}")
    if failed:
        sys.exit(f"{len(failed)} download(s) failed: {' '.join(failed)}")
    log(f"fetched {len(rows)} assemblies")


if __name__ == "__main__":
    main()
