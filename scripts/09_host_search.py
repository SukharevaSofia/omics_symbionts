"""Step 09 -- can something outside the symbiont supply what it is missing?

For each candidate, search the proteome of every donor mapped to it with the
*specific* models for the genes the symbiont lacks, then put each hit through
checks before it is called anything at all.

A donor is either the eukaryotic host or a co-resident symbiont in the same cell.
The distinction matters for how a hit is judged:

  cosymbiont      A second bacterium sharing the bacteriocyte, assembled
                  separately. The mealybug system is the reference case:
                  Tremblaya princeps lives inside Moranella endobia, and their
                  biosynthetic pathways are already known to interleave. Here a
                  hit means the gene exists in the other genome -- a separate
                  assembly, so the contamination question does not arise.
  eukaryote_host  The insect. Here contamination is the whole problem: insect
                  assemblies routinely carry symbiont contigs, so a "host gene"
                  may be the symbiont's own copy in a mis-binned bin.

The contamination test used here is introns. A spliced gene cannot be bacterial,
and a bacterial contig cannot produce one, so a multi-exon host gene is host.
A single-exon hit on a short scaffold is the signature of a contaminant contig
and is reported as such. This is decidable from the host's own GFF, needs no
database, and does not depend on GC, which overlaps between insects and their
symbionts far too much to separate them.

What this step still cannot do, and does not claim: show that a protein is
expressed, delivered to the right compartment, or functional. Targeting is left
as an explicitly weak compositional flag; TargetP and SignalP need a licence
click, and localisation is out of scope either way.

Usage:
    python -I scripts/09_host_search.py [--host-table config/hosts.tsv]
"""
from __future__ import annotations

import argparse
import gzip
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from common import (  # noqa: E402
    CONFIG, REFDATA, RESULTS, TABLES, log, read_tsv, run, write_tsv,
)

# Same relaxed band as 04_hmm_screen: a hit between this fraction of the trusted
# cutoff and the cutoff itself is recorded but never counted as supply.
RELAXED_FRACTION = 0.4

HOSTS = RESULTS / "hosts"
MAX_BACTERIAL_SCAFFOLD_BP = 200_000
# Genes with no eukaryotic counterpart. Finding an aminoacyl-tRNA synthetase in an
# insect is not evidence of anything: the insect has its own, as every eukaryote
# does, and a hit says only that the model is conserved. These are the genes where
# a eukaryotic hit is genuinely surprising -- bacterial tRNA maturation and
# anticodon modification with no eukaryotic equivalent -- so a real one means either
# horizontal transfer into the host, or a symbiont contig inside the host assembly.
BACTERIA_SPECIFIC = {
    # No eukaryotic counterpart, so a hit in an insect proteome is either
    # horizontal transfer or a symbiont contig in the assembly.
    "tilS", "queA", "queC", "queD", "queE", "queF", "queG",   # lysidine; de novo queuosine
    "rnpA", "ssrA", "smpB", "arfA", "arfB",                   # RNase P protein subunit; trans-translation
    "tsaB", "tsaE", "cmoA", "cmoB", "mnmC", "trmD", "rnd",
}

# Deliberately NOT in that set, though all are bacterial tRNA genes: each has a
# well-known eukaryotic homologue, usually mitochondrial, so a hit in an insect is
# the insect's own enzyme and says nothing about supply.
#   mnmA -> TRMU/MTU1      mnmG -> MTO1       mnmE -> GTPBP3
#   tgt  -> QTRT1          cca  -> TRNT1      tsaD -> OSGEP (KEOPS)
#   tadA -> ADAT2/ADAT3    truA -> PUS1/PUS3  miaA -> TRIT1
# Every aminoacyl-tRNA synthetase is excluded for the same reason, and more
# bluntly: every eukaryote has a full set, cytoplasmic and mitochondrial.

AARS = {
    "alaS", "argS", "asnS", "aspS", "cysS", "glnS", "gltX", "glyQ", "glyS",
    "glyQS", "hisS", "ileS", "leuS", "lysS", "metG", "pheS", "pheT", "proS",
    "serS", "thrS", "trpS", "tyrS", "valS",
}


def nterm_flag(seq: str) -> str:
    """Very weak heuristic for a mitochondrial transit peptide: the first 25
    residues are enriched in Arg/Ser/Leu/Ala and depleted of acidic residues.
    Reported as a flag, never as a localisation call."""
    n = seq[:25]
    if not n:
        return "na"
    basic = sum(n.count(c) for c in "RK")
    acidic = sum(n.count(c) for c in "DE")
    rich = sum(n.count(c) for c in "RSLA")
    return "possible_transit" if (acidic == 0 and basic >= 2
                                  and rich >= 8) else "none"


def opentext(p: Path):
    return gzip.open(p, "rt") if p.suffix == ".gz" else open(p)


def protein_structure(gff: Path | None) -> dict[str, tuple[str, int]]:
    """protein id -> (scaffold, number of CDS exons), read from the donor's GFF.

    Exon count is the contamination test: a spliced gene is eukaryotic and
    cannot have come from a bacterial contig.
    """
    out: dict[str, tuple[str, int]] = {}
    if gff is None or not gff.exists():
        return out
    counts: dict[str, int] = defaultdict(int)
    scaf: dict[str, str] = {}
    with opentext(gff) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            m = re.search(r"protein_id=([^;]+)", f[8])
            if not m:
                continue
            pid = m.group(1)
            counts[pid] += 1
            scaf.setdefault(pid, f[0])
    for pid, n in counts.items():
        out[pid] = (scaf[pid], n)
    return out


def scaffold_lengths(fna: Path | None) -> dict[str, int]:
    out: dict[str, int] = {}
    if fna is None or not fna.exists():
        return out
    name, n = None, 0
    with opentext(fna) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    out[name] = n
                name, n = line[1:].split()[0], 0
            else:
                n += len(line.strip())
    if name:
        out[name] = n
    return out


def read_faa(faa: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name, buf = None, []
    with opentext(faa) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def subset_hmms(wanted: set[str], out: Path) -> int:
    lib = REFDATA / "targets.hmm"
    keep, block, writing, cur = [], [], False, None
    for line in lib.read_text().splitlines(keepends=True):
        if line.startswith("HMMER3"):
            block, writing, cur = [line], True, None
            continue
        if writing:
            block.append(line)
            if line.startswith("ACC "):
                cur = line.split()[1]
            elif line.startswith("NAME "):
                cur = cur or line.split()[1]
            if line.startswith("//"):
                if cur in wanted:
                    keep.extend(block)
                writing = False
    out.write_text("".join(keep))
    return sum(1 for ln in keep if ln.startswith("HMMER3"))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--host-table", default=str(CONFIG / "hosts.tsv"))
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()

    host_table = Path(args.host_table)
    if not host_table.exists():
        sys.exit(f"{host_table} missing -- map each symbiont to a donor first")
    donors: dict[str, list[dict]] = defaultdict(list)
    for h in read_tsv(host_table):
        if h.get("host_accession") and h["host_accession"] != "NA":
            donors[h["symbiont_accession"]].append(h)

    p = TABLES / "outliers.tsv"
    ranked = read_tsv(p) if p.exists() else read_tsv(TABLES / "gap_scores.tsv")
    picks = [r for r in ranked if r["accession"] in donors]
    if not picks:
        sys.exit("no ranked genome has a donor mapped in the host table")

    calls: dict[str, set[str]] = defaultdict(set)
    for g in read_tsv(TABLES / "gene_calls_resolved.tsv"):
        if g["call"] == "confident":
            calls[g["accession"]].add(g["gene"])

    models = read_tsv(TABLES / "models.tsv")
    by_gene: dict[str, list[str]] = {}
    cutoff: dict[str, float] = {}
    for m in models:
        if m["model_type"] == "hmm":
            by_gene.setdefault(m["gene"], []).append(m["model"])
            cutoff[m["model"]] = float(m["cutoff"]) if m["cutoff"] else 0.0
    model_to_gene = {m: g for g, ms in by_gene.items() for m in ms}

    HOSTS.mkdir(parents=True, exist_ok=True)
    rows = []
    for r in picks:
        acc = r["accession"]
        missing = sorted({g for g in (r.get("L3_missing", "") + ";"
                                      + r.get("L4_missing", "")).split(";") if g}
                         | (AARS - calls[acc]))
        if not missing:
            continue
        log(f"\n{r['organism'][:46]}: {len(missing)} gene(s) missing, "
            f"{len(donors[acc])} donor(s)")

        for h in donors[acc]:
            hacc, dtype = h["host_accession"], h.get("donor_type", "eukaryote_host")
            hdir = HOSTS / hacc
            if not list(hdir.rglob("protein.faa")):
                try:
                    run(["datasets", "download", "genome", "accession", hacc,
                         "--include", "protein,genome,gff3",
                         "--filename", str(HOSTS / f"{hacc}.zip")], timeout=3600)
                    run(["unzip", "-oq", str(HOSTS / f"{hacc}.zip"), "-d", str(hdir)])
                except Exception as exc:  # noqa: BLE001
                    log(f"  {h['host_name']}: download failed: {str(exc)[:120]}")
                    continue
            faa = next(iter(hdir.rglob("protein.faa")), None)
            if faa is None:
                log(f"  {h['host_name']}: no proteome -- a transcriptome (TSA) "
                    "fallback would be needed, and is out of scope here")
                continue
            gff = next(iter(hdir.rglob("genomic.gff")), None)
            fna = next((q for q in hdir.rglob("*_genomic.fna")
                        if "cds_from" not in q.name), None)
            struct = protein_structure(gff)
            lens = scaffold_lengths(fna)
            seqs = read_faa(faa)

            wanted = {m for g in missing for m in by_gene.get(g, [])}
            if not wanted:
                continue
            sub = REFDATA / f"missing_{acc}_{hacc}.hmm"
            n_mod = subset_hmms(wanted, sub)
            dom = HOSTS / f"{acc}_vs_{hacc}.domtbl"
            run(["hmmsearch", "--cpu", str(args.threads), "-E", "1e-5",
                 "--domtblout", str(dom), "-o", "/dev/null", str(sub), str(faa)])

            best: dict[tuple[str, str], dict] = {}
            for line in dom.read_text().splitlines():
                if line.startswith("#"):
                    continue
                f = line.split()
                if len(f) < 14:
                    continue
                model = f[4] if f[4] != "-" else f[3]
                gene = model_to_gene.get(model)
                if gene is None:
                    continue
                prot, score = f[0], float(f[7])
                # The symbiont's own genes were called present only at the model's
                # trusted cutoff (04_hmm_screen). Accepting a donor hit on an
                # E-value alone would compare "absent at TC" against "present at
                # E<1e-5" and manufacture supply out of the difference.
                tc = cutoff.get(model, 0.0)
                if tc and score < RELAXED_FRACTION * tc:
                    continue
                meets_tc = (not tc) or score >= tc
                scaf, n_exon = struct.get(prot, ("", 0))
                slen = lens.get(scaf, 0)

                if dtype == "cosymbiont":
                    contam = "na_separate_assembly"
                elif n_exon >= 2:
                    contam = f"pass_spliced_{n_exon}_exons"
                elif not struct:
                    contam = "unknown_no_gff"
                elif slen and slen < MAX_BACTERIAL_SCAFFOLD_BP:
                    contam = f"FAIL_single_exon_on_{slen}bp_scaffold"
                else:
                    contam = f"weak_single_exon_on_{slen}bp_scaffold"

                if dtype == "cosymbiont":
                    interp = ("donor_encodes_gene" if meets_tc
                              else "donor_hit_below_trusted_cutoff")
                elif not contam.startswith(("pass", "na", "weak")):
                    interp = "likely_symbiont_contamination_in_host_assembly"
                elif gene in BACTERIA_SPECIFIC:
                    interp = ("host_gene_of_bacterial_type_HGT_candidate"
                              if meets_tc else "weak_bacterial_type_hit")
                else:
                    interp = "host_native_homolog_expected_not_evidence"

                rec = {
                    "symbiont": acc, "symbiont_name": r["organism"],
                    "donor": h["host_name"], "donor_accession": hacc,
                    "donor_type": dtype, "missing_gene": gene,
                    "donor_protein": prot, "bitscore": f"{score:.1f}",
                    "model": model, "scaffold": scaf,
                    "scaffold_bp": slen, "cds_exons": n_exon,
                    "trusted_cutoff": tc, "meets_trusted_cutoff": int(meets_tc),
                    "contamination_check": contam,
                    "targeting_flag": nterm_flag(seqs.get(prot, "")),
                    "interpretation": interp,
                    "status": ("candidate"
                               if meets_tc and contam.startswith(("pass", "na"))
                               else "rejected"),
                }
                key = (gene, hacc)
                if key not in best or score > float(best[key]["bitscore"]):
                    best[key] = rec
            rows.extend(best.values())
            found = sorted({v["missing_gene"] for v in best.values()
                            if v["status"] == "candidate"})
            log(f"  {h['host_name'][:38]:40s} [{dtype}] "
                f"{len(found)}/{len(missing)} at trusted cutoff: "
                f"{' '.join(found) or '-'}")
            if dtype == "eukaryote_host":
                hgt = sorted({v["missing_gene"] for v in best.values()
                              if v["interpretation"].endswith("HGT_candidate")})
                bad = sum(1 for v in best.values()
                          if v["interpretation"].startswith("likely_symbiont"))
                log(f"    of those, bacteria-specific (would need HGT): "
                    f"{' '.join(hgt) or 'none'}")
                log(f"    rejected as symbiont contigs in the host assembly: {bad}")

    write_tsv(TABLES / "host_candidates.tsv", rows)
    ok = sum(1 for r in rows if r["status"] == "candidate")
    log(f"\n{len(rows)} hit(s), {ok} surviving the contamination check. "
        "A surviving hit says the donor genome encodes the enzyme -- not that the "
        "protein is made, delivered, or used by the symbiont.")


if __name__ == "__main__":
    main()
