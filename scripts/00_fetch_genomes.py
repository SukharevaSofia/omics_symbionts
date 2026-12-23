"""Step 00 -- build the genome tier table and download assemblies.

Selection follows PLAN.md 2.4. Two points that decide whether the statistics mean
anything:

* **Completeness is assembly quality, not marker completeness.** We require
  assembly_level == "Complete Genome". A CheckM/BUSCO threshold would delete the
  entire study population, because a 112 kb symbiont is ~5% "complete" by design.

* **One genome per species.** RefSeq holds dozens of Buchnera and hundreds of
  Mycoplasma assemblies. Without species-level deduplication the regression is
  pseudoreplicated and a handful of over-sequenced genera decide the result.

Usage:
    python -I scripts/00_fetch_genomes.py [--max-per-tier N] [--no-download]
"""
from __future__ import annotations

import argparse
import csv
import gzip
import io
import random
import shutil
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from common import (  # noqa: E402
    CONFIG, FETCH_WORKERS, GENOMES, TABLES, fetch, genome_fna, log, read_tsv, run, write_tsv,
)

SUMMARY = {
    "refseq": "https://ftp.ncbi.nlm.nih.gov/genomes/refseq/bacteria/assembly_summary.txt",
    "genbank": "https://ftp.ncbi.nlm.nih.gov/genomes/genbank/bacteria/assembly_summary.txt",
}

# Size bounds in bp. Tier D is curated by name, not by size.
TIERS = [("A", 0, 300_000), ("B", 300_000, 1_000_000), ("C", 1_000_000, 3_000_000)]


def load_summary(source: str, path: Path) -> list[dict]:
    """assembly_summary.txt: two comment lines, the second is the header."""
    rows = []
    with open(path, newline="") as fh:
        header = None
        for line in fh:
            if line.startswith("#"):
                header = line.lstrip("#").strip().split("\t")
                continue
            if header is None:
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != len(header):
                # Never skip these: a corrupt table looks like a few odd rows.
                raise ValueError(f"{path.name}: row has {len(f)} fields, header has "
                                 f"{len(header)} -- corrupt download: {line[:80]!r}")
            r = dict(zip(header, f))
            r["source"] = source
            rows.append(r)
    return rows


def tier_for(size: int) -> str | None:
    for name, lo, hi in TIERS:
        if lo <= size < hi:
            return name
    return None


def species_key(r: dict) -> str:
    """Genus + species, so strains collapse. 'Candidatus' is kept because it
    distinguishes real lineages here."""
    name = (r.get("organism_name") or "").replace("Candidatus ", "Ca. ")
    parts = name.split()
    # "Ca." is a prefix, not the genus: two words would collapse to genus level.
    n = 3 if parts and parts[0] == "Ca." else 2
    return " ".join(parts[:n])


def pick_best(group: list[dict]) -> dict:
    """Prefer RefSeq over GenBank, reference/representative over na, then the
    largest assembly (a truncated assembly of the same species is worse)."""
    def score(r):
        return (
            r["source"] == "refseq",
            r.get("refseq_category", "na") != "na",
            int(r.get("genome_size") or 0),
        )
    return max(group, key=score)


def download_genome(acc: str, tries: int = 3) -> None:
    """Fetch one assembly. Unpacked aside and renamed, so an interrupted run never
    leaves a truncated genome that a later run would accept as complete."""
    try:
        genome_fna(acc)
        return
    except FileNotFoundError:
        pass
    zp, tmp = GENOMES / f"{acc}.zip", GENOMES / f".{acc}.tmp"
    for attempt in range(1, tries + 1):
        shutil.rmtree(tmp, ignore_errors=True)
        try:
            # Bounded, because `datasets` has no timeout of its own.
            run(["datasets", "download", "genome", "accession", acc,
                 "--include", "genome,gbff", "--filename", str(zp)], timeout=600)
            run(["unzip", "-oq", str(zp), "-d", str(tmp)])
            shutil.rmtree(GENOMES / acc, ignore_errors=True)
            tmp.rename(GENOMES / acc)
            genome_fna(acc)
            return
        except Exception:  # noqa: BLE001
            if attempt == tries:
                raise
            time.sleep(5 * attempt)
        finally:
            zp.unlink(missing_ok=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-per-tier", type=int, default=0,
                    help="cap genomes per tier (0 = no cap); tier C is subsampled")
    ap.add_argument("--no-download", action="store_true")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    random.seed(args.seed)

    rows: list[dict] = []
    for source, url in SUMMARY.items():
        p = fetch(url, TABLES.parent / "refdata" / f"assembly_summary_{source}.txt",
                  min_bytes=10_000_000, tries=20)
        s = load_summary(source, p)
        log(f"{source}: {len(s)} assemblies")
        rows.extend(s)

    complete = [
        r for r in rows
        if r.get("assembly_level") == "Complete Genome"
        and (r.get("genome_size") or "").isdigit()
        and r.get("version_status") == "latest"
    ]
    log(f"complete genomes, latest version: {len(complete)}")

    # Tier assignment, then one genome per species.
    by_species: dict[str, list[dict]] = {}
    for r in complete:
        t = tier_for(int(r["genome_size"]))
        if t is None:
            continue
        r["tier"] = t
        by_species.setdefault(species_key(r), []).append(r)

    chosen = [pick_best(g) for g in by_species.values()]
    log(f"after species-level deduplication: {len(chosen)}")

    # Tier D: curated free-living controls, by name.
    controls = read_tsv(CONFIG / "control_genomes.tsv")
    ctrl_acc = {c["accession"] for c in controls}
    chosen = [c for c in chosen if c["assembly_accession"] not in ctrl_acc]

    out: list[dict] = []
    for tier in ("A", "B", "C"):
        members = [c for c in chosen if c["tier"] == tier]
        if args.max_per_tier and len(members) > args.max_per_tier:
            members = random.sample(members, args.max_per_tier)
            log(f"tier {tier}: subsampled to {len(members)}")
        for r in members:
            out.append({
                "accession": r["assembly_accession"],
                "tier": tier,
                "organism": r.get("organism_name", ""),
                "species": species_key(r),
                "genome_size": r["genome_size"],
                "source": r["source"],
                "host": r.get("host", ""),
                "refseq_category": r.get("refseq_category", "na"),
            })
    for c in controls:
        out.append({
            "accession": c["accession"], "tier": c["tier"],
            "organism": c["organism"], "species": c["organism"],
            "genome_size": "", "source": "refseq", "host": "",
            "refseq_category": "control",
        })

    write_tsv(TABLES / "genome_tiers.tsv", out)
    for t in ("A", "B", "C", "D"):
        log(f"  tier {t}: {sum(1 for r in out if r['tier'] == t)}")

    if args.no_download:
        return

    log(f"downloading {len(out)} assemblies ...")
    failed = []
    with ThreadPoolExecutor(FETCH_WORKERS) as ex:
        jobs = {ex.submit(download_genome, r["accession"]): r["accession"] for r in out}
        for i, j in enumerate(as_completed(jobs), 1):
            if j.exception():
                failed.append(jobs[j])
                log(f"  FAILED {jobs[j]}: {str(j.exception())[:200]}")
            if i % 100 == 0:
                log(f"  {i}/{len(out)}")

    if failed:
        (TABLES / "download_failures.txt").write_text("\n".join(failed) + "\n")
        log(f"{len(failed)} downloads failed -- see tables/download_failures.txt")


if __name__ == "__main__":
    main()
