"""Step 05 -- codon counts from the re-called CDS, whole-proteome and core-set.

Codons come from the Prodigal CDS of step 02, so gene calls and codon counts share
one consistent source.

Two counts per genome, because of the circularity in PLAN.md 2.2(f): codon usage is
measured from an annotation whose gaps are the thing under study, so a gene that is
missing takes its codons with it and a lost tRNA can look merely "unused".

  whole  every re-called CDS -- usage-weighted, reflects real demand
  core   only CDS hitting a universal core model (ribosomal proteins, EF-Tu, EF-G,
         RNAP subunits). Present and detectable in every genome in the study, so this
         count does not depend on how much of the rest of the genome survived.

The core-set gap is the anchor for the headline claim; the whole-proteome gap is the
biologically weighted one. They are reported side by side.

Usage:
    python -I scripts/05_codon_usage.py [--accession ACC]
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from common import (  # noqa: E402
    ANNOT, HMMOUT, TABLES, genome_table, log, read_tsv, shard, write_tsv,
)
from decoding import sense_codons  # noqa: E402


# Core markers are selected at a relaxed cutoff for the same reason step 06 exists:
# trusted cutoffs are tuned for RefSeq naming and reject divergent symbiont orthologs,
# and in the pilot the tier-A genomes cleared only 15-21 of 48 core models at full
# cutoff. The job here is only to pick a set of conserved CDS to count codons from,
# and a ribosomal-protein model scoring above 40% of its cutoff is a ribosomal
# protein. Using the strict cutoff would thin the anchor set in exactly the genomes
# that need it.
CORE_RELAXED_FRACTION = 0.4


def core_protein_ids(acc: str, core_models: dict[str, float]) -> set[str]:
    """Proteins hitting a core marker at or above a relaxed fraction of its cutoff."""
    dom = HMMOUT / f"{acc}.domtbl"
    if not dom.exists():
        return set()
    ids: set[str] = set()
    for line in dom.read_text().splitlines():
        if line.startswith("#"):
            continue
        f = line.split()
        if len(f) < 14:
            continue
        # Query ACCESSION (col 5), not NAME (col 4) -- see 04_hmm_screen.parse_domtbl.
        target, score = f[0], float(f[7])
        model = f[4] if f[4] != "-" else f[3]
        cut = core_models.get(model)
        if cut is not None and score >= CORE_RELAXED_FRACTION * cut:
            ids.add(target)
    return ids


def annotation_stats(acc: str | None) -> dict[str, dict]:
    """Per-genome annotation stats, shard first.

    Under a SLURM array, step 02 writes results/shards/annotation/<acc>.tsv and the
    merged annotation_stats.tsv does not exist until collect.py runs in the joint
    stage. Reading only the merged table made every array task crash here -- and the
    local test missed it because a merged table left over from an earlier serial run
    was sitting in results/tables/. Shard first, merged table as the fallback for a
    joint run.
    """
    if acc:
        p = shard("annotation", acc)
        if p.exists():
            return {r["accession"]: r for r in read_tsv(p)}
    p = TABLES / "annotation_stats.tsv"
    if p.exists():
        return {r["accession"]: r for r in read_tsv(p)}
    return {}


def count_codons(cds: Path, table: int, keep: set[str] | None) -> Counter:
    valid = set(sense_codons(table))
    counts: Counter = Counter()
    seq: list[str] = []
    include = True

    def flush():
        if not include:
            return
        s = "".join(seq).upper().replace("U", "T")
        # Prodigal CDS are complete codons in frame; drop the terminal stop.
        for i in range(0, len(s) - 2, 3):
            c = s[i:i + 3]
            if c in valid:
                counts[c] += 1

    for line in cds.read_text().splitlines():
        if line.startswith(">"):
            flush()
            seq.clear()
            pid = line[1:].split()[0]
            include = keep is None or pid in keep
        elif include:
            seq.append(line.strip())
    flush()
    return counts


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--accession")
    args = ap.parse_args()

    models = read_tsv(TABLES / "models.tsv")
    core_models = {
        m["model"]: float(m["cutoff"])
        for m in models if m["layer"] == "CORE" and m["cutoff"]
    }
    log(f"core marker models: {len(core_models)}")

    stats = annotation_stats(args.accession)
    genomes = genome_table()
    if args.accession:
        genomes = [g for g in genomes if g["accession"] == args.accession]

    rows = []
    for i, g in enumerate(genomes, 1):
        acc = g["accession"]
        cds = ANNOT / f"{acc}.cds.fna"
        if not cds.exists():
            continue
        if acc not in stats:
            log(f"  {acc}: no annotation stats -- run 02_reannotate.py first")
            continue
        table = int(stats[acc]["transl_table"])
        core_ids = core_protein_ids(acc, core_models)
        whole = count_codons(cds, table, None)
        core = count_codons(cds, table, core_ids) if core_ids else Counter()
        rows.append({
            "accession": acc, "transl_table": table,
            "n_core_proteins": len(core_ids),
            "whole_total": sum(whole.values()),
            "core_total": sum(core.values()),
            "whole_counts": json.dumps(dict(whole)),
            "core_counts": json.dumps(dict(core)),
        })
        if i % 25 == 0:
            log(f"  {i}/{len(genomes)}")

    if args.accession:
        write_tsv(shard("codons", args.accession), rows)
    else:
        write_tsv(TABLES / "codon_counts.tsv", rows)

    thin = [r for r in rows if int(r["n_core_proteins"]) < 20]
    if thin:
        log(f"WARNING: {len(thin)} genomes have <20 core proteins detected; "
            "their core-set gap is unreliable and is flagged downstream")


if __name__ == "__main__":
    main()
