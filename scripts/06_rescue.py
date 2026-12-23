"""Step 06 -- validate every absent call before counting it as a loss.

An annotation gap and a real gene loss are indistinguishable in a results table, and
the pilot showed how large that effect is: Carsonella scored 0/22 synthetases by gene
symbol and 12/22 by sequence. So no gene is counted lost until a six-frame search of
the nucleotide assembly has failed to find it.

**This step is not optional cleanup; it is where presence is decided.** NCBIfam
trusted cutoffs are calibrated to assign names safely in RefSeq, not to recognise
25%-identity orthologs. In the pilot, E. coli had 25/27 synthetases above cutoff
while all three tier-A symbionts had *zero* -- every one of their synthetases landed
in the relaxed `candidate` band. Treating cutoff-passing as presence would therefore
hand back the same L2 = 1.000 artifact that symbol-based calling produced, because
the bias again tracks divergence and so tracks genome reduction. The cutoff sorts
candidates; the sequence evidence here decides them.

Each `absent` or `candidate` call from step 04 is re-checked with tblastn against the
assembly and reclassified:

  absent          no hit -- a real loss, counts toward the gap
  pseudogene      hit present but short relative to the reference (truncated/frameshifted)
  annotation_miss full-length hit that Prodigal or the HMM missed -- does NOT count

Queries come from reference proteins of genomes that have the gene confidently, so
the search is calibrated within the dataset rather than against E. coli alone.

Usage:
    python -I scripts/06_rescue.py [--evalue 1e-5] [--threads 4]
"""
from __future__ import annotations

import argparse
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from common import (  # noqa: E402
    ANNOT, HMMOUT, REFDATA, TABLES, genome_fna, log, read_tsv, run, write_tsv,
)

# An ORF shorter than this fraction of the reference is treated as a remnant.
#
# The test is applied to the length of the CALLED PROTEIN, not to tblastn alignment
# coverage. Alignment coverage conflates divergence with truncation: a 31%-identity
# Carsonella ortholog aligns over a fraction of its length while being perfectly
# intact, and scoring it by coverage threw away two thirds of the genes the
# validation run had already shown to be present. ORF length separates the two
# cleanly -- a divergent gene is full-length, a pseudogene is short.
PSEUDO_LENGTH_RATIO = 0.6
MAX_QUERIES_PER_GENE = 5


def read_fasta(path: Path) -> dict[str, str]:
    seqs, name, buf = {}, None, []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def best_hits_per_model(acc: str, models: set[str]) -> dict[str, str]:
    """Protein ID of the best confident hit for each model, from step 04 domtbl."""
    dom = HMMOUT / f"{acc}.domtbl"
    out: dict[str, tuple[str, float]] = {}
    if not dom.exists():
        return {}
    for line in dom.read_text().splitlines():
        if line.startswith("#"):
            continue
        f = line.split()
        if len(f) < 14:
            continue
        # Query ACCESSION (col 5), not NAME (col 4) -- see 04_hmm_screen.parse_domtbl.
        model = f[4] if f[4] != "-" else f[3]
        if model not in models:
            continue
        target, score = f[0], float(f[7])
        if model not in out or score > out[model][1]:
            out[model] = (target, score)
    return {m: v[0] for m, v in out.items()}


def build_query_bank(calls: list[dict], models: list[dict]) -> dict[str, list[str]]:
    """For each gene, collect reference protein sequences from genomes that have it
    confidently. Calibrating within the dataset beats a single E. coli query."""
    gene_models = defaultdict(set)
    for m in models:
        if m["model_type"] == "hmm":
            gene_models[m["gene"]].add(m["model"])

    have = defaultdict(list)
    for c in calls:
        if c["call"] == "confident":
            have[c["gene"]].append(c["accession"])

    bank: dict[str, list[str]] = {}
    for gene, accs in have.items():
        seqs = []
        for acc in accs[:MAX_QUERIES_PER_GENE * 3]:
            faa = ANNOT / f"{acc}.faa"
            if not faa.exists():
                continue
            hits = best_hits_per_model(acc, gene_models[gene])
            if not hits:
                continue
            prots = read_fasta(faa)
            for pid in hits.values():
                if pid in prots:
                    seqs.append(prots[pid].rstrip("*"))
            if len(seqs) >= MAX_QUERIES_PER_GENE:
                break
        if seqs:
            bank[gene] = seqs[:MAX_QUERIES_PER_GENE]
    return bank


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--evalue", default="1e-5")
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()

    models = read_tsv(TABLES / "models.tsv")
    calls = [c for c in read_tsv(TABLES / "gene_calls.tsv") if c["layer"] != "CORE"]
    bank = build_query_bank(calls, models)
    log(f"query bank: {len(bank)} genes with reference sequences")

    to_check = defaultdict(list)
    for c in calls:
        if c["call"] in ("absent", "candidate") and c["gene"] in bank:
            to_check[c["accession"]].append(c["gene"])
    log(f"{sum(len(v) for v in to_check.values())} calls to re-check "
        f"across {len(to_check)} genomes")

    ref_len = {g: sorted(len(s) for s in seqs)[len(seqs) // 2]
               for g, seqs in bank.items()}
    gene_models = defaultdict(set)
    for m in models:
        if m["model_type"] == "hmm":
            gene_models[m["gene"]].add(m["model"])

    verdicts: dict[tuple[str, str], dict] = {}
    for i, (acc, genes) in enumerate(to_check.items(), 1):
        try:
            fna = genome_fna(acc)
        except FileNotFoundError:
            continue

        # Route 1: the HMM already found a protein (a `candidate` call). Judge it by
        # ORF length against the reference, not by alignment coverage.
        prots = read_fasta(ANNOT / f"{acc}.faa") if (ANNOT / f"{acc}.faa").exists() else {}
        hmm_found: dict[str, int] = {}
        for gene in genes:
            hits = best_hits_per_model(acc, gene_models[gene])
            for pid in hits.values():
                if pid in prots:
                    hmm_found[gene] = max(hmm_found.get(gene, 0),
                                          len(prots[pid].rstrip("*")))

        resolved_here = set()
        for gene, plen in hmm_found.items():
            ratio = plen / max(ref_len.get(gene, plen), 1)
            verdicts[(acc, gene)] = {
                "accession": acc, "gene": gene,
                "verdict": "divergent_full_length" if ratio >= PSEUDO_LENGTH_RATIO
                           else "pseudogene",
                "evidence": "hmm_orf_length",
                "length_ratio": round(ratio, 3), "bitscore": "",
            }
            resolved_here.add(gene)

        genes = [g for g in genes if g not in resolved_here]
        if not genes:
            if i % 10 == 0:
                log(f"  {i}/{len(to_check)}")
            continue
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            q = tdp / "q.faa"
            qlen: dict[str, int] = {}
            with open(q, "w") as fh:
                for gene in genes:
                    for j, s in enumerate(bank[gene]):
                        qid = f"{gene}__{j}"
                        qlen[qid] = len(s)
                        fh.write(f">{qid}\n{s}\n")
            db = tdp / "t.fna"
            db.write_text(fna.read_text())
            run(["makeblastdb", "-in", str(db), "-dbtype", "nucl"])
            r = run(["tblastn", "-query", str(q), "-db", str(db),
                     "-outfmt", "6 qseqid pident length evalue bitscore",
                     "-evalue", args.evalue, "-num_threads", str(args.threads),
                     "-max_target_seqs", "5", "-seg", "no"])

        best: dict[str, tuple[int, float]] = {}
        for line in r.stdout.splitlines():
            qid, pid, ln, ev, bs = line.split("\t")
            gene = qid.split("__")[0]
            cov = int(ln) / max(qlen[qid], 1)
            cur = best.get(gene)
            if cur is None or float(bs) > cur[1]:
                best[gene] = (cov, float(bs))

        # Route 2: the HMM found nothing, so search the assembly in six frames. Here
        # any solid hit means the gene exists but was missed by gene calling or by
        # the model -- that is an annotation miss, not a loss.
        for gene in genes:
            if gene in best:
                cov, bs = best[gene]
                verdicts[(acc, gene)] = {
                    "accession": acc, "gene": gene,
                    "verdict": "annotation_miss" if cov >= 0.3 else "pseudogene",
                    "evidence": "tblastn", "length_ratio": round(cov, 3),
                    "bitscore": round(bs, 1),
                }
            else:
                verdicts[(acc, gene)] = {
                    "accession": acc, "gene": gene, "verdict": "absent",
                    "evidence": "tblastn", "length_ratio": 0, "bitscore": 0,
                }
        if i % 10 == 0:
            log(f"  {i}/{len(to_check)}")

    write_tsv(TABLES / "rescue.tsv", list(verdicts.values()))

    # Apply verdicts to a SEPARATE table. Overwriting gene_calls.tsv made the
    # pipeline order-dependent in a way that fails silently: collect.py rebuilds
    # gene_calls.tsv from the shards, so any later collect -- a retry, a resumed
    # run -- discarded the rescue and 07 then scored raw cutoff calls, inflating
    # L2/L3/L4 toward 1.00 with nothing in the logs to say why. Keeping the raw
    # calls immutable and writing the resolved set alongside makes every step
    # idempotent and re-runnable in any order.
    updated = []
    promoted = 0
    for c in read_tsv(TABLES / "gene_calls.tsv"):
        v = verdicts.get((c["accession"], c["gene"]))
        if "call_raw" not in c or not c["call_raw"]:
            c["call_raw"] = c["call"]
        if v and v["verdict"] in ("divergent_full_length", "annotation_miss"):
            if c["call"] != "confident":
                promoted += 1
            c["call"] = "confident"
        elif v:
            c["call"] = "absent"
        updated.append(c)
    write_tsv(TABLES / "gene_calls_resolved.tsv", updated)
    log(f"{promoted} calls promoted from absent/candidate to present "
        "(annotation misses that would have been counted as losses)")


if __name__ == "__main__":
    main()
