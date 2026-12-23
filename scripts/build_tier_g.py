"""Build tier G -- the incomplete-recovery control.

Tier E asks "what gap does fragmentation invent?" and answers it by shredding a
genome into contigs while keeping every base. That is the wrong failure mode for
the genomes this cohort actually ranks highest. A metagenome-assembled genome is
not shredded; it is *partial*. Whole regions were never binned, CheckM reports 83%
or 94% rather than 100%, and the bases that are missing are missing entirely.

This matters because six of the ten genomes that exceed their predicted gap are
MAGs or sub-complete assemblies. For each of them the same observation supports two
incompatible readings -- "this organism cannot read these codons" and "this bin
does not contain those tRNA genes" -- and nothing in the pipeline so far tells them
apart.

So: take a genome whose true gap is zero, delete sequence until a target fraction
remains, and run it through the pipeline unchanged. Whatever gap appears is what
incompleteness alone produces at that level of recovery. A candidate whose gap is
far above the curve measured here is making a claim that incompleteness cannot
account for; a candidate that sits on it is not.

Deletion is in blocks, not by fine shredding, and the survivors are emitted as runs
of consecutive blocks. That is deliberate: tier E already covers breakpoint damage,
and mixing the two would leave the result unattributable. Here the contigs stay
long and the only damage is absence.

Two sources, because the answer depends on genome size -- a single tRNA gene is a
far larger share of a 263 kb symbiont than of a 4.6 Mb free-living genome, and
every candidate is small:

    GCF_000005845.2  E. coli K-12 MG1655           4.6 Mb, the tier D reference
    GCF_000331975.1  Ca. Uzinura diaspidicola      263 kb, tier A, 32 tRNAs, gap 0.0

Which blocks get deleted is recorded in config/tier_g_blocks.tsv, taken from the
genomes of the published run, and replayed by default. The published run drew them
with Python's hash(), which is randomised per process, so they cannot be re-derived
from a seed. With --fresh, or without the table, new blocks are drawn from the seed;
those are the same on every run.

Usage:
    python -I scripts/build_tier_g.py [--fresh] [--seed N]
    # then re-run steps 02-06 for the new accessions, and 07-10
"""
from __future__ import annotations

import argparse
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from build_tier_e import read_genome  # noqa: E402
from common import (CONFIG, GENOMES, TABLES, genome_fna, log, read_tsv,  # noqa: E402
                    write_tsv)

RECORDED = CONFIG / "tier_g_blocks.tsv"

# How much of the genome survives binning. Chosen to bracket the CheckM values of
# the candidates in this cohort (83% and 94%), with 70% as a lower bound on what
# anyone would still call a genome.
RECOVERY_LEVELS = [0.95, 0.90, 0.85, 0.80, 0.70]
REPLICATES = 3
# Granularity of what a binner loses in one piece. Capped at 25 kb, but scaled
# down so that every genome has at least 50 blocks: at a fixed 25 kb a 263 kb
# symbiont can only lose sequence in 9.5% steps, which silently turns a "95%
# recovered" replicate into a 90.5% one and makes the whole curve unreadable.
MIN_BLOCKS = 50
MAX_BLOCK_BP = 25_000


def block_size(total: int) -> int:
    return max(1_000, min(MAX_BLOCK_BP, total // MIN_BLOCKS))

SOURCES = [
    ("GCF_000005845.2", "E. coli K-12"),
    ("GCF_000331975.1", "Ca. Uzinura diaspidicola"),
]


def choose_blocks(n_blocks: int, keep_fraction: float, rng: random.Random) -> set[int]:
    """Which blocks to delete."""
    n_drop = round(n_blocks * (1 - keep_fraction))
    return set(rng.sample(range(n_blocks), min(n_drop, n_blocks)))


def drop_blocks(seq: str, doomed: set[int], block_bp: int) -> list[str]:
    """Delete the chosen blocks, return the surviving runs as contigs."""
    blocks = [seq[i:i + block_bp] for i in range(0, len(seq), block_bp)]
    contigs, run = [], []
    for i, b in enumerate(blocks):
        if i in doomed:
            if run:
                contigs.append("".join(run))
                run = []
        else:
            run.append(b)
    if run:
        contigs.append("".join(run))
    return [c for c in contigs if len(c) >= 500]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--fresh", action="store_true",
                    help="draw new deletions instead of replaying the recorded ones")
    args = ap.parse_args()

    recorded: dict[tuple[str, int], tuple[int, set[int]]] = {}
    if not args.fresh and RECORDED.exists():
        for r in read_tsv(RECORDED):
            recorded[(r["accession"], int(r["replicon"]))] = (
                int(r["block_bp"]), {int(i) for i in r["dropped"].split(",") if i})
    log("replaying the recorded deletions" if recorded
        else f"drawing new deletions, seed {args.seed}")

    new_rows = []
    for src_acc, src_label in SOURCES:
        recs = read_genome(genome_fna(src_acc))
        total = sum(len(s) for _, s in recs)
        log(f"source {src_acc} ({src_label}): {total:,} bp")

        for level in RECOVERY_LEVELS:
            for rep in range(1, REPLICATES + 1):
                # A string seed is hashed with SHA-512, so it gives the same draw in
                # every process. hash() of a tuple holding a string does not.
                rng = random.Random(f"{src_acc}|{level}|{rep}|{args.seed}")
                tag = src_acc.split("_")[1].split(".")[0][-4:]
                acc = f"TIERG_{tag}_{int(level * 100)}pct_r{rep}"
                d = GENOMES / acc / "ncbi_dataset" / "data" / acc
                d.mkdir(parents=True, exist_ok=True)

                contigs = []
                for n, (_, seq) in enumerate(recs):
                    if recorded:
                        bp, doomed = recorded[(acc, n)]
                    else:
                        bp = block_size(total)
                        doomed = choose_blocks(len(range(0, len(seq), bp)), level, rng)
                    contigs += drop_blocks(seq, doomed, bp)
                with open(d / f"{acc}_genomic.fna", "w") as fh:
                    for i, c in enumerate(contigs, 1):
                        fh.write(f">{acc}_contig{i}\n")
                        for j in range(0, len(c), 70):
                            fh.write(c[j:j + 70] + "\n")

                kept = sum(len(c) for c in contigs)
                realized = kept / total
                log(f"  {acc}: {len(contigs)} contigs, {kept:,} bp "
                    f"({realized:.1%} retained)")
                if abs(realized - level) > 0.02:
                    log(f"    WARNING: wanted {level:.0%}, got {realized:.1%} "
                        f"-- block size {block_size(total):,} bp is too coarse")
                new_rows.append({
                    "accession": acc, "tier": "G",
                    "organism": f"{src_label} {int(level * 100)}% recovered rep{rep}",
                    "species": f"TierG {src_acc} {level}", "genome_size": str(kept),
                    "recovered_fraction": f"{realized:.4f}",
                    "source": "simulated", "host": "",
                    "refseq_category": "incompleteness_control",
                })

    p = TABLES / "genome_tiers.tsv"
    rows = [r for r in read_tsv(p) if r["tier"] != "G"] + new_rows
    write_tsv(p, rows)
    log(f"added {len(new_rows)} tier G genomes; re-run steps 02-06 for them, "
        "then 07-10")


if __name__ == "__main__":
    main()
