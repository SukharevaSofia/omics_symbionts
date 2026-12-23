"""Build tier E -- the artifact floor.

Takes a free-living genome with a known-zero gap and shreds it into contigs at
decreasing N50, then runs it through the same pipeline. Whatever gap appears is
produced purely by assembly fragmentation, because the biology is identical and the
true answer is zero.

That number is the floor: no genome's gap means anything unless it exceeds it. The
original project draft had no such control, and without it "this symbiont cannot read
CGA" and "this assembly is in pieces" are the same observation.

Fragmenting also breaks genes at contig boundaries, which is exactly how a real
draft assembly loses them -- so this measures gene-call loss and tRNA-call loss
together, as they co-occur in practice.

Usage:
    python -I scripts/build_tier_e.py [--source GCF_000005845.2]
"""
from __future__ import annotations

import argparse
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from common import GENOMES, TABLES, genome_fna, log, read_tsv, write_tsv  # noqa: E402

N50_LEVELS = [50_000, 20_000, 5_000, 2_000]
REPLICATES = 2


def read_genome(fna: Path) -> list[tuple[str, str]]:
    recs, name, buf = [], None, []
    for line in fna.read_text().splitlines():
        if line.startswith(">"):
            if name:
                recs.append((name, "".join(buf)))
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name:
        recs.append((name, "".join(buf)))
    return recs


def shred(seq: str, mean_len: int, rng: random.Random) -> list[str]:
    """Cut into fragments of exponentially distributed length. Gaps are NOT
    introduced -- every base is kept, so the only damage is the breakpoints."""
    out, pos = [], 0
    while pos < len(seq):
        n = max(500, int(rng.expovariate(1 / mean_len)))
        out.append(seq[pos:pos + n])
        pos += n
    return [f for f in out if len(f) >= 500]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", default="GCF_000005845.2")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    src = genome_fna(args.source)
    recs = read_genome(src)
    total = sum(len(s) for _, s in recs)
    log(f"source {args.source}: {total:,} bp in {len(recs)} replicon(s)")

    new_rows = []
    for n50 in N50_LEVELS:
        for rep in range(1, REPLICATES + 1):
            rng = random.Random(args.seed * 1000 + n50 + rep)
            acc = f"TIERE_{n50 // 1000}kb_r{rep}"
            d = GENOMES / acc / "ncbi_dataset" / "data" / acc
            d.mkdir(parents=True, exist_ok=True)
            out = d / f"{acc}_genomic.fna"
            frags = []
            for name, seq in recs:
                frags += shred(seq, n50, rng)
            with open(out, "w") as fh:
                for i, f in enumerate(frags, 1):
                    fh.write(f">{acc}_contig{i}\n")
                    for j in range(0, len(f), 70):
                        fh.write(f[j:j + 70] + "\n")
            kept = sum(len(f) for f in frags)
            log(f"  {acc}: {len(frags)} contigs, {kept:,} bp "
                f"({kept / total:.1%} of source retained)")
            new_rows.append({
                "accession": acc, "tier": "E",
                "organism": f"E. coli fragmented N50~{n50//1000}kb rep{rep}",
                "species": f"TierE {n50}", "genome_size": str(kept),
                "source": "simulated", "host": "", "refseq_category": "artifact_control",
            })

    p = TABLES / "genome_tiers.tsv"
    rows = [r for r in read_tsv(p) if r["tier"] != "E"] + new_rows
    write_tsv(p, rows)
    log(f"added {len(new_rows)} tier E genomes; re-run steps 02-06")


if __name__ == "__main__":
    main()
