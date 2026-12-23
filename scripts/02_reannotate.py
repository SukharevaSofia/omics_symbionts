"""Step 02 -- uniform gene calling with Prodigal.

This step is load-bearing. PLAN.md 1.5(i): NCBI gene symbols vanish as genomes
shrink (E. coli 4,648 symbols, Carsonella 47, Nasuia 0), and that bias is monotonic
in genome size, so any symbol-based analysis fabricates the expected result.
Re-calling every genome the same way removes both that bias and the RefSeq/GenBank
annotation-pipeline split (tier A is often GenBank-only).

The genetic code is read from the submitted annotation, never assumed. Hodgkinia and
the Mycoplasmas use table 4 (UGA = Trp); calling them under table 11 truncates genes
at every tryptophan codon and would wreck exactly the genomes the project is about.

Usage:
    python -I scripts/02_reannotate.py [--accession ACC] [--threads N]
"""
from __future__ import annotations

import argparse
import gzip
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from common import (  # noqa: E402
    ANNOT, TABLES, asm_dir, genome_fna, genome_table, log, run, shard, write_tsv,
)

# Prodigal cannot train a model on very little sequence; below this it runs in
# anonymous (meta) mode with pre-trained profiles instead.
MIN_TRAIN_BP = 100_000


def transl_table(acc: str, fna: Path) -> tuple[int, str]:
    """Determine the genetic code. Returns (table, how_determined).

    Never defaults silently. In the pilot, Hodgkinia and Nasuia both use table 4
    (UGA = Trp) and both would have been called under table 11 had the GBFF been
    missing -- truncating every gene at its first tryptophan codon, in two of the
    three most interesting genomes in the set. So when the annotation does not state
    a code, it is determined empirically rather than assumed.
    """
    d = asm_dir(acc)
    for pat in ("*.gbff", "*.gbff.gz"):
        for p in d.glob(pat):
            opener = gzip.open if p.suffix == ".gz" else open
            try:
                with opener(p, "rt", errors="replace") as fh:
                    text = fh.read(8_000_000)
            except OSError:
                continue
            tables = [int(m) for m in re.findall(r"/transl_table=(\d+)", text)]
            if tables:
                return max(set(tables), key=tables.count), "gbff"
    return infer_table(fna), "inferred"


def infer_table(fna: Path) -> int:
    """Call genes under tables 11 and 4 and keep whichever codes more.

    A table-4 genome called under table 11 terminates every ORF at its first TGA, so
    total coding bases drop sharply. The reverse costs little, so the comparison is
    asymmetric in the direction that makes it safe.
    """
    import tempfile

    best, best_coding = 11, -1
    for table in (11, 4):
        with tempfile.TemporaryDirectory() as td:
            cds = Path(td) / "cds.fna"
            try:
                run(["prodigal", "-i", str(fna), "-d", str(cds), "-o", "/dev/null",
                     "-q", "-g", str(table), "-p", "single"])
            except RuntimeError:
                continue
            coding = sum(
                len(ln.strip()) for ln in cds.read_text().splitlines()
                if not ln.startswith(">")
            )
        if coding > best_coding:
            best, best_coding = table, coding
    return best


def genome_length(fna: Path) -> int:
    return sum(
        len(line.strip()) for line in fna.read_text().splitlines()
        if not line.startswith(">")
    )


def call_genes(acc: str, fna: Path, table: int) -> dict:
    faa = ANNOT / f"{acc}.faa"
    cds = ANNOT / f"{acc}.cds.fna"
    gff = ANNOT / f"{acc}.gff"

    length = genome_length(fna)
    mode = "single" if length >= MIN_TRAIN_BP else "meta"
    cmd = ["prodigal", "-i", str(fna), "-a", str(faa), "-d", str(cds),
           "-o", str(gff), "-f", "gff", "-q", "-g", str(table)]
    if mode == "meta":
        # -p meta carries its own code profiles; -g is not accepted with it.
        cmd = ["prodigal", "-i", str(fna), "-a", str(faa), "-d", str(cds),
               "-o", str(gff), "-f", "gff", "-q", "-p", "meta"]
    else:
        cmd += ["-p", "single"]

    try:
        run(cmd)
    except RuntimeError:
        # Fall back to meta mode if training failed for any reason.
        mode = "meta-fallback"
        run(["prodigal", "-i", str(fna), "-a", str(faa), "-d", str(cds),
             "-o", str(gff), "-f", "gff", "-q", "-p", "meta"])

    n_cds = sum(1 for ln in faa.read_text().splitlines() if ln.startswith(">"))
    coding = sum(
        len(ln.strip()) for ln in cds.read_text().splitlines()
        if not ln.startswith(">")
    )
    return {
        "accession": acc, "transl_table": table, "prodigal_mode": mode,
        "genome_bp": length, "n_cds": n_cds,
        "coding_density": round(coding / length, 4) if length else 0,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--accession")
    args = ap.parse_args()

    genomes = genome_table()
    if args.accession:
        genomes = [g for g in genomes if g["accession"] == args.accession]

    out, failed = [], []
    for i, g in enumerate(genomes, 1):
        acc = g["accession"]
        try:
            fna = genome_fna(acc)
        except FileNotFoundError:
            failed.append(acc)
            continue
        table, how = transl_table(acc, fna)
        try:
            rec = call_genes(acc, fna, table)
        except Exception as exc:  # noqa: BLE001
            failed.append(acc)
            log(f"  FAILED {acc}: {str(exc)[:150]}")
            continue
        rec.update(tier=g["tier"], organism=g["organism"], table_source=how)
        out.append(rec)
        if table != 11:
            log(f"  {acc} uses translation table {table} ({g['organism'][:40]})")
        if i % 25 == 0:
            log(f"  {i}/{len(genomes)}")

    if args.accession:
        # One shard per genome; collect.py merges. See common.shard.
        if out:
            write_tsv(shard("annotation", args.accession), out)
    else:
        write_tsv(TABLES / "annotation_stats.tsv", out)
    if failed:
        log(f"{len(failed)} genomes failed gene calling")


if __name__ == "__main__":
    main()
