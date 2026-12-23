"""Step 04 -- symbol-blind gene detection: HMMER for proteins, Infernal for ncRNAs.

This replaces annotation symbols entirely (PLAN.md 1.5i). Detection runs against the
Prodigal-called proteome from step 02, so every genome is treated identically.

Two cutoff tiers, because NCBIfam trusted cutoffs are tuned to avoid false positives
in RefSeq, not to find 25%-identity symbiont orthologs:

  confident  score >= the model's trusted sequence cutoff
  candidate  score >= RELAXED_FRACTION x cutoff

Only `confident` counts as present. `candidate` is the band where the tblastn rescue
in step 07 decides. Reporting both is what separates "this gene is gone" from "this
gene is too divergent for the model", and those are different claims.

rnpB and ssrA are non-coding and are searched with cmsearch against the genome. An
HMMER-only screen would call RNase P RNA absent in every genome including E. coli.

Usage:
    python -I scripts/04_hmm_screen.py [--accession ACC] [--threads N]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from common import (  # noqa: E402
    ANNOT, HMMOUT, REFDATA, TABLES, genome_fna, genome_table, log, read_tsv,
    run, shard, write_tsv,
)

RELAXED_FRACTION = 0.4


def parse_domtbl(path: Path) -> dict[str, tuple[str, float]]:
    """Best full-sequence bitscore per model.

    Key on the query ACCESSION (column 5), not the query NAME (column 4). NCBIfam
    HMMs carry NAME "PRK00010.1" with ACC "NF000585.0", and models.tsv indexes by
    accession -- keying on the name matches nothing and calls every gene absent in
    every genome. Falls back to the name when a model has no accession set.
    """
    best: dict[str, tuple[str, float]] = {}
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        f = line.split()
        if len(f) < 14:
            continue
        target, qname, qacc, score = f[0], f[3], f[4], float(f[7])
        model = qacc if qacc != "-" else qname
        prev = best.get(model)
        if prev is None or score > prev[1]:
            best[model] = (target, score)
    return best


def parse_cmsearch(path: Path) -> dict[str, tuple[str, float]]:
    best: dict[str, tuple[str, float]] = {}
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        f = line.split()
        if len(f) < 15:
            continue
        # cmsearch --tblout: col 3 is the query NAME ("RNaseP_bact_a"), col 4 is the
        # ACCESSION ("RF00010"), which is what models.tsv holds. Reading the name
        # column called rnpB and ssrA absent in every genome including E. coli --
        # a 100% false-positive rate that looks like a universal biological finding.
        model, score = f[3], float(f[14])
        prev = best.get(model)
        if prev is None or score > prev[1]:
            best[model] = (f[0], score)
    return best


def screen(acc: str, models: list[dict], threads: int) -> list[dict]:
    faa = ANNOT / f"{acc}.faa"
    if not faa.exists():
        raise FileNotFoundError(f"{faa} missing -- run 02_reannotate.py")

    dom = HMMOUT / f"{acc}.domtbl"
    if not dom.exists():
        run(["hmmsearch", "--cpu", str(threads), "-E", "1e-3",
             "--domtblout", str(dom), "-o", "/dev/null",
             str(REFDATA / "targets.hmm"), str(faa)])
    hmm_hits = parse_domtbl(dom)

    cms = HMMOUT / f"{acc}.cmsearch.tbl"
    if not cms.exists():
        run(["cmsearch", "--cpu", str(threads), "--rfam", "--cut_ga",
             "--tblout", str(cms), "-o", "/dev/null",
             str(REFDATA / "ncrna.cm"), str(genome_fna(acc))])
    cm_hits = parse_cmsearch(cms)

    rows = []
    for m in models:
        mid = m["model"]
        if m["model_type"] == "cm":
            hit = cm_hits.get(mid)
            rows.append({
                "accession": acc, "gene": m["gene"], "layer": m["layer"],
                "model": mid, "score": hit[1] if hit else "",
                "cutoff": "rfam_ga",
                "call": "confident" if hit else "absent",
            })
            continue
        hit = hmm_hits.get(mid)
        cutoff = float(m["cutoff"]) if m["cutoff"] else 0.0
        if hit is None:
            call = "absent"
        elif hit[1] >= cutoff:
            call = "confident"
        elif hit[1] >= RELAXED_FRACTION * cutoff:
            call = "candidate"
        else:
            call = "absent"
        rows.append({
            "accession": acc, "gene": m["gene"], "layer": m["layer"],
            "model": mid, "score": round(hit[1], 1) if hit else "",
            "cutoff": cutoff, "call": call,
        })
    return rows


def collapse(rows: list[dict]) -> list[dict]:
    """A gene may have several models (rnpB has two Rfam classes). Keep the best
    call per (accession, gene): confident > candidate > absent."""
    rank = {"confident": 0, "candidate": 1, "absent": 2}
    best: dict[tuple[str, str], dict] = {}
    for r in rows:
        k = (r["accession"], r["gene"])
        if k not in best or rank[r["call"]] < rank[best[k]["call"]]:
            best[k] = r
    return list(best.values())


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--accession")
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()

    models = read_tsv(TABLES / "models.tsv")
    genomes = genome_table()
    if args.accession:
        genomes = [g for g in genomes if g["accession"] == args.accession]

    rows = []
    for i, g in enumerate(genomes, 1):
        try:
            rows += screen(g["accession"], models, args.threads)
        except Exception as exc:  # noqa: BLE001
            log(f"  FAILED {g['accession']}: {str(exc)[:150]}")
        if i % 10 == 0:
            log(f"  {i}/{len(genomes)}")

    rows = collapse(rows)
    if args.accession:
        # One shard per genome; collect.py merges. See common.shard.
        write_tsv(shard("genes", args.accession), rows)
    else:
        write_tsv(TABLES / "gene_calls.tsv", rows)

    from collections import Counter
    log(f"gene calls: {Counter(r['call'] for r in rows).most_common()}")


if __name__ == "__main__":
    main()
