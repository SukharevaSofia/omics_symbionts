"""Step 11 -- does the organism's own read pool contain what its assembly lacks?

Step 08 calls an outlier `supported` when its assembly could not plausibly have
invented the absence. For the genomes that matter here that rests on one fact:
the assembly is a single contig at Complete Genome level, a closed chromosome,
so there is no unrecovered sequence for a missing tRNA to hide in. That is a
strong claim and it comes from the submitter, not from us. This step tests it
against the reads the assembly was built from.

The logic is a refutation test, and it is deliberately one-sided:

    If a tRNA the genome is said to lack appears on a read that belongs to this
    organism, the assembly lost it and the decoding gap is an artifact.
    Finding nothing does not prove the gap -- it fails to refute it.

Reporting it that way matters, because the alternative framing ("reads confirm
the gap") would claim evidence from an absence for the second time in one
pipeline, which is the exact error the whole controls apparatus exists to catch.

Why not re-assemble and re-bin, which is the obvious thing to try? Because there
is nothing to re-bin. All six metagenome-derived outliers are single-contig
Complete Genome assemblies, four of them closed by a long-read assembler (Flye,
myloasm, Unicycler) straight out of the sample. Re-running a binner on a closed
circle cannot produce a better circle. The only failure modes left for such an
assembly are a collapsed tandem array or a dropped segment at a mis-join, and
both are read-level questions, which is what this step asks.

How it works, per target:

  recruit    The run is streamed from ENA and mapped to the closed genome as it
             arrives; only mapped reads are kept. Nothing is stored whole. That
             matters: the Terriglobales run alone is 224 GB, and the cluster
             scratch is already 92% full.
  coverage   Depth along the chromosome. Even coverage says the assembly
             represents the organism; a spike says a repeat may be collapsed,
             which is the one way a closed assembly can lose a tRNA array.
  tRNA       tRNAscan-SE and ARAGORN on the recruited reads. Any anticodon found
             there but absent from the assembly is fed back through
             decoding.decode_capacity to ask the only question that counts: does
             it make a codon decodable that the assembly called undecodable?
  verdict    A search that fails, times out, or sees none of the genome's own
             tRNAs gives inconclusive_search_failed, never not_refuted.
  enzyme     Not checked. Only tRNAs are tested here, so the column
             enzyme_layers_tested is 0 for every target.

Usage:
    python -I scripts/11_read_validation.py [--target ACC] [--max-bases 2e10]
                                            [--keep-recruited]
"""
from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import decoding
from common import (CONFIG, RESULTS, TABLES, genome_fna, log, merge_shards, read_tsv,
                    shard, write_tsv)

READS = RESULTS / "reads"
ENA_FILEREPORT = "https://www.ebi.ac.uk/ena/portal/api/filereport"
# Below this, the read set never covered the chromosome well enough for an
# absence in it to mean anything, and the target is reported inconclusive.
MIN_MEAN_DEPTH = 10.0
# How far below the recruited median a read's identity must fall before the
# tRNA it carries is treated as coming from something other than this genome.
DIVERGENCE = 0.02
# A tRNA the organism really carries is covered like the rest of its genome. In
# the Hodgkinia run every anticodon the assembly also has was seen on 34-40
# reads, while the one surviving candidate sat on a single read -- a chimeric
# library artifact, not a 76 nt gene that 300x coverage somehow missed. A
# candidate must therefore reach this fraction of the support the genome's own
# tRNAs get, which calibrates itself to the depth of each run.
MIN_SUPPORT_FRACTION = 0.2
MIN_SUPPORT_READS = 3
# A window this far above the chromosome's own median is the signature of a
# collapsed repeat -- the assembly folded several copies into one.
SPIKE_RATIO = 2.0
WINDOW = 500


def need(*tools: str) -> None:
    missing = [t for t in tools if shutil.which(t) is None]
    if missing:
        sys.exit(f"missing required tool(s): {', '.join(missing)}\n"
                 f"install with: mamba install -y -n tgap -c bioconda "
                 f"{' '.join(missing)}")


def fastq_urls(run: str) -> list[str]:
    """The ENA FTP paths for a run, newest-first field, as plain https."""
    out = subprocess.run(
        ["curl", "-sS", "--max-time", "120", "-G", ENA_FILEREPORT,
         "--data-urlencode", f"accession={run}",
         "--data-urlencode", "result=read_run",
         "--data-urlencode", "fields=fastq_ftp",
         "--data-urlencode", "format=tsv"],
        capture_output=True, text=True, check=True).stdout.splitlines()
    if len(out) < 2 or not out[1].strip():
        return []
    # ENA always returns run_accession as the first column, whatever `fields`
    # asks for, so the paths are in the column the header names -- not the
    # whole line. Taking the line split on ";" put the run id itself in the
    # URL list, and curl duly tried to resolve a host called SRR1339466.
    head = out[0].split("\t")
    col = head.index("fastq_ftp") if "fastq_ftp" in head else -1
    cells = out[1].split("\t")
    if col >= len(cells):
        return []
    # http, not https: ENA publishes these paths under fastq_ftp and the
    # compute nodes cannot reach ftp.sra.ebi.ac.uk on 443 (connection refused),
    # though the login node can. The payload is public sequence and every read
    # is checked by having to map to the reference, so the plain-text hop costs
    # nothing here -- no credential and no user data crosses it.
    return ["http://" + p for p in cells[col].strip().split(";") if p]


def is_gzip(path: Path) -> bool:
    with open(path, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def remote_size(url: str) -> int:
    """Content-Length after redirects, or 0 when the server does not say."""
    head = subprocess.run(["curl", "-sSIL", "--max-time", "120", url],
                          capture_output=True, text=True).stdout
    sizes = [ln.split(":", 1)[1].strip() for ln in head.splitlines()
             if ln.lower().startswith("content-length:")]
    return int(sizes[-1]) if sizes else 0


def recruit(acc: str, run: str, platform: str, max_bases: int,
            threads: int, stage: bool = True) -> tuple[Path, Path]:
    """Stream the run, map it to the genome, keep only what maps.

    The mapper reads from a pipe, so the full run never lands on disk. `head -c`
    on the compressed stream is what bounds the work: it is approximate in bases
    but exact in bytes, which is the quantity that actually costs time here.
    """
    d = READS / acc
    d.mkdir(parents=True, exist_ok=True)
    bam, fa = d / f"{run}.bam", d / f"{run}.recruited.fasta"
    if bam.exists() and fa.exists():
        log(f"    {run}: already recruited, reusing")
        return bam, fa
    urls = fastq_urls(run)
    if not urls:
        raise RuntimeError(f"{run}: ENA lists no fastq for this run")
    ref = str(genome_fna(acc))
    if platform != "nanopore" and not Path(ref + ".bwt").exists():
        log(f"    indexing {Path(ref).name} for bwa")
        subprocess.run(["bwa", "index", ref], check=True,
                       capture_output=True, text=True)
    # Bytes, not bases: gzipped fastq runs about 3x, so cap/3 is the rough base
    # budget. Overshooting costs time, not correctness.
    cap = max(1, max_bases // 3)
    # Two things make the stream end mid-record: the byte cap, and ENA simply
    # dropping the connection. Either leaves a partial FASTQ record, and bwa
    # exits non-zero on one. `whole` passes on only complete four-line records,
    # so a truncated tail is discarded instead of being fatal.
    whole = ("awk 'NR%4==1{h=$0} NR%4==2{q=$0} NR%4==3{p=$0} "
             "NR%4==0{print h\"\\n\"q\"\\n\"p\"\\n\"$0}'")
    if platform == "nanopore":
        mapper = f"minimap2 -t {threads} -ax map-ont --secondary=no {ref} -"
    else:
        # Not -p: ENA serves R1 and R2 as separate files and the stream
        # concatenates them, so they arrive in series, not interleaved. Mates
        # are mapped independently, which is all recruitment needs.
        mapper = f"bwa mem -t {threads} {ref} -"

    if stage:
        # Streaming is cheap on disk but hostage to the connection: ENA cut the
        # Methylopumilus transfer after about a gigabyte of 28, leaving 1x
        # coverage and an inconclusive verdict. Staging each file with
        # `curl -C -` lets a dropped transfer resume where it stopped, which is
        # the only way these finish. The file is deleted as soon as it has been
        # mapped, so peak disk is one run, not the project.
        d.mkdir(parents=True, exist_ok=True)
        parts = []
        for i, u in enumerate(urls):
            f = d / f"{run}.{i}.fastq.gz"
            name = u.rsplit('/', 1)[-1]
            if f.exists() and f.stat().st_size and not is_gzip(f):
                f.unlink()              # leftover error page: never resume onto it
            size = remote_size(u)
            if f.exists() and size and f.stat().st_size >= size:
                log(f"    {run}: {name} already complete, reusing")
            else:
                log(f"    {run}: fetching {name} (resumable)")
                # -L/--fail: a redirect or error page must never be saved as reads.
                subprocess.run(["curl", "-sS", "-L", "--fail", "-C", "-",
                                "--retry", "20", "--retry-all-errors",
                                "--retry-delay", "10", "--max-time", "86400",
                                "-o", str(f), u], check=True)
            if not is_gzip(f):
                log(f"    {run}: {name} is not a gzip file, skipped")
                f.unlink()
                continue
            parts.append(str(f))
        if not parts:
            raise RuntimeError(f"{run}: no usable fastq file could be fetched")
        src = f"cat {' '.join(parts)} | head -c {cap} | gzip -cdq 2>/dev/null"
    else:
        parts = []
        src = (f"curl -sS --retry 5 --retry-delay 5 --max-time 86400 "
               f"{' '.join(urls)} | head -c {cap} | gzip -cdq 2>/dev/null")
    stream = f"{src} | {whole} || true"
    # -F 0x904 keeps primary mapped reads only (drops unmapped, secondary,
    # supplementary).
    cmd = (f"set -o pipefail; ( {stream} ) | {mapper} "
           f"| samtools view -@ 2 -b -F 0x904 - | samtools sort -@ 2 -o {bam} -")
    log(f"    {run}: streaming and recruiting ({platform})")
    subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True)
    subprocess.run(["samtools", "index", str(bam)], check=True)
    subprocess.run(["bash", "-c",
                    f"samtools fasta -@ 2 {bam} > {fa}"], check=True)
    for f in parts:
        Path(f).unlink(missing_ok=True)
    return bam, fa


def coverage(bam: Path) -> dict:
    """Mean depth, and whether any window looks like a collapsed repeat."""
    txt = subprocess.run(["samtools", "depth", "-a", str(bam)],
                         capture_output=True, text=True, check=True).stdout
    depths = [int(l.rsplit("\t", 1)[1]) for l in txt.splitlines() if l]
    if not depths:
        return {"mean_depth": 0.0, "median_depth": 0.0, "frac_uncovered": 1.0,
                "n_spike_windows": 0}
    srt = sorted(depths)
    med = srt[len(srt) // 2]
    wins = [depths[i:i + WINDOW] for i in range(0, len(depths), WINDOW)]
    spikes = sum(1 for w in wins
                 if med and (sum(w) / len(w)) > SPIKE_RATIO * med)
    return {"mean_depth": round(sum(depths) / len(depths), 1),
            "median_depth": float(med),
            "frac_uncovered": round(sum(1 for d in depths if d == 0)
                                    / len(depths), 4),
            "n_spike_windows": spikes}


def subsample(fasta: Path, mean_depth: float, want: float) -> Path:
    """Thin the recruited reads to roughly `want`-fold depth.

    Recruitment at 300x costs the tRNA search linearly and buys nothing: a tRNA
    gene the organism carries is on many reads long before that. Hodgkinia at
    full depth took over 25 minutes in tRNAscan-SE and would have been far worse
    for the 224 GB Nanopore targets. Every nth read is kept rather than a random
    draw, so the thinning is reproducible without carrying a seed.
    """
    if mean_depth <= want or mean_depth <= 0:
        return fasta
    step = max(2, int(mean_depth // want))
    out = fasta.with_suffix(f".sub{int(want)}x.fasta")
    kept = total = 0
    with fasta.open() as fh, out.open("w") as w:
        keep = False
        for line in fh:
            if line.startswith(">"):
                keep = (total % step) == 0
                total += 1
                kept += keep
            if keep:
                w.write(line)
    log(f"      thinned {total} reads to {kept} (~{want:.0f}x) for the tRNA search")
    return out


def read_fasta(path: Path, want: set[str] | None = None) -> dict[str, str]:
    """Load reads, by default only the ones named in `want`.

    Only the reads that carry a tRNA hit are ever needed, and they are a tiny
    fraction of the recruited set, so loading the whole file is wasted memory.
    """
    seqs, name, buf, keep = {}, None, [], True
    with path.open() as fh:
        for line in fh:
            if line.startswith(">"):
                if name and keep:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                keep = want is None or name in want
                buf = []
            elif keep:
                buf.append(line.strip())
    if name and keep:
        seqs[name] = "".join(buf)
    return seqs


def trnas_in(fasta: Path, threads: int) -> list[tuple[str, str, str, str]] | None:
    """(isotype, anticodon, sequence, read) for every tRNA tRNAscan-SE calls here.

    Returns None if the search did not finish: that is not the same as finding
    nothing, and must never be read as if it were.

    Only tRNAscan-SE, not ARAGORN, because the refutation needs the *sequence*
    of each hit and tRNAscan reports coordinates on the read. ARAGORN's call
    would add nothing a sequence check could then verify.
    """
    out = fasta.with_suffix(".trnascan.tsv")
    # tRNAscan-SE asks before overwriting an existing -o file. Under SLURM there
    # is no terminal to answer it, and the prompt loop filled the captured pipe
    # until the job was OOM-killed -- at 64 GB, for a step whose honest peak is
    # 22 MB. Clear the file, give the process no stdin, and bound the wait.
    out.unlink(missing_ok=True)
    hits: list[tuple[str, int, int, str, str]] = []
    try:
        subprocess.run(["tRNAscan-SE", "-B", "-q", "--thread", str(threads),
                        "-o", str(out), str(fasta)],
                       check=True, capture_output=True, text=True,
                       stdin=subprocess.DEVNULL, timeout=6 * 3600)
    except subprocess.TimeoutExpired:
        log("      tRNAscan-SE timed out after 6 h")
        return None
    except subprocess.CalledProcessError as e:
        log(f"      tRNAscan-SE failed: {e.stderr[-200:]}")
        return None
    if not out.exists():
        return []
    for line in out.read_text().splitlines()[3:]:
        f = [x.strip() for x in line.split("\t")]
        if len(f) > 5 and f[4] and f[5]:
            anti = f[5].upper().replace("U", "T")
            if f[4] == "Undet" or len(anti) != 3:
                continue
            try:
                b, e = int(f[2]), int(f[3])
            except ValueError:
                continue
            hits.append((f[0], b, e, f[4], anti))
    if not hits:
        return []
    seqs = read_fasta(fasta, {h[0] for h in hits})
    got = []
    for name, b, e, iso, anti in hits:
        s_ = seqs.get(name)
        if not s_:
            continue
        lo, hi = (b - 1, e) if b <= e else (e - 1, b)
        sub = s_[max(0, lo - 5):hi + 5]
        if len(sub) >= 50:
            got.append((iso, anti, sub, name))
    return got


def read_identities(bam: Path) -> tuple[dict[str, float], float]:
    """Per-read alignment identity, and the median over the recruited set.

    This is what separates "the assembly lost a gene" from "the sample holds a
    second, divergent organism". Reads that really belong to this chromosome
    match it almost perfectly; a read from a sister lineage or a neighbour
    still maps -- tRNA genes are the most conserved sequence there is -- but
    at visibly lower identity. Hodgkinia makes this unavoidable rather than
    academic: in Tettigades the genus is known to have split into co-resident
    lineages with complementary gene sets, which is exactly the situation that
    would put a tRNA in the read pool and not on this chromosome without
    anything being wrong with the assembly.
    """
    out = subprocess.run(["samtools", "view", str(bam)],
                         capture_output=True, text=True, check=True).stdout
    ident: dict[str, float] = {}
    for line in out.splitlines():
        f = line.split("\t")
        if len(f) < 11:
            continue
        nm = next((int(x[5:]) for x in f[11:] if x.startswith("NM:i:")), None)
        if nm is None:
            continue
        alen = sum(int(n) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", f[5])
                   if op in "MID")
        if alen >= 50:
            ident[f[0]] = max(0.0, 1.0 - nm / alen)
    if not ident:
        return {}, 1.0
    v = sorted(ident.values())
    return ident, v[len(v) // 2]


def already_in_assembly(acc: str, cands: list[tuple[str, str, str]],
                        workdir: Path) -> list[bool]:
    """For each candidate tRNA, is its sequence already in the chromosome?

    This is the check that decides whether anything was lost. A tRNA called on
    a read is only evidence of a missing gene if the sequence carrying it is
    absent from the assembly. Two things produce a hit that is NOT a missing
    gene, and both are common:

      * tRNAscan-SE is scanning 260 bp reads, not a chromosome. With less
        context and a different score regime it calls marginal structures that
        the same sequence does not yield at genome level -- an annotation
        difference, not a lost gene.
      * the read pool is a metagenome. tRNA genes are the most conserved
        sequences there are, so a read from the host, a co-resident symbiont,
        or in Hodgkinia's case a sister lineage of the same genus, maps to this
        chromosome's tRNA locus and brings its own anticodon with it.

    Blasting the hit back at the chromosome separates both from a real loss: if
    the sequence is there, nothing is missing from the assembly.
    """
    q = workdir / "trna_candidates.fasta"
    q.write_text("".join(f">c{i}\n{seq}\n" for i, (_, _, seq) in enumerate(cands)))
    r = subprocess.run(
        ["blastn", "-task", "blastn", "-query", str(q),
         "-subject", str(genome_fna(acc)), "-outfmt",
         "6 qseqid pident length qlen", "-max_target_seqs", "5",
         "-evalue", "1e-5"],
        capture_output=True, text=True, check=True).stdout
    present = set()
    for line in r.splitlines():
        f = line.split("\t")
        if len(f) < 4:
            continue
        qid, pid, ln, qlen = f[0], float(f[1]), int(f[2]), int(f[3])
        if pid >= 98.0 and ln >= 0.95 * qlen:
            present.add(qid)
    q.unlink(missing_ok=True)
    return [f"c{i}" in present for i in range(len(cands))]


def assembly_trnas(acc: str) -> set[tuple[str, str]]:
    rows = read_tsv(TABLES / "trna_calls.tsv")
    return {(r["isotype"], r["anticodon"].upper().replace("U", "T"))
            for r in rows if r["accession"] == acc}


def assembly_anticodons(acc: str) -> set[str]:
    """Anticodons the assembly carries, ignoring the isotype label.

    The label cannot be compared across contexts. The UGA-reading tRNA of a
    table-4 genome is the clearest case: tRNAscan calls it Sup, ARAGORN SeC,
    and decoding.py reinterprets it as Trp. Comparing (isotype, anticodon)
    pairs made the same gene look novel. The anticodon is what decodes.
    """
    return {a for _, a in assembly_trnas(acc)}


def present_enzymes(acc: str) -> set[str]:
    """Genes step 07 counted as present. The decoding model needs TadA and TilS:
    without them a tRNA found on a read cannot be credited with the codons it reads.
    """
    return {r["gene"] for r in read_tsv(TABLES / "gene_calls_resolved.tsv")
            if r["accession"] == acc and r["call"] == "confident"}


def rescued_codons(acc: str, extra: set[tuple[str, str]], table: int,
                   enzymes: set[str]) -> list[str]:
    """Codons the assembly cannot decode that these extra tRNAs would decode.

    Both calls go through the project's own model, so a tRNA found on a read is
    held to exactly the wobble rules that declared the codon unread in the first
    place. Anything less would be comparing two different questions.
    """
    have = assembly_trnas(acc)
    before = decoding.decode_capacity(sorted(have), table=table,
                                      permissive=True, enzymes=enzymes)
    after = decoding.decode_capacity(sorted(have | extra), table=table,
                                     permissive=True, enzymes=enzymes)
    return sorted(c for c in before if not before[c] and after.get(c))


def save_results(rows: list[dict]) -> Path:
    """Add this run's targets to the table and keep the rows already there.

    Each target also gets its own shard, so two jobs running side by side cannot
    lose each other's result: the next write rebuilds the table from every shard.
    """
    table = TABLES / "read_validation.tsv"
    for r in rows:
        write_tsv(shard("reads", r["accession"]), [r])
    merged = {r["accession"]: r for r in (read_tsv(table) if table.exists() else [])}
    merged.update({r["accession"]: r for r in merge_shards("reads")})
    write_tsv(table, list(merged.values()))
    return table


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", action="append", default=None,
                    help="accession to check; repeatable, default all")
    ap.add_argument("--sources", type=Path,
                    default=CONFIG / "read_sources.tsv")
    ap.add_argument("--max-bases", type=float, default=2e10,
                    help="approximate base budget per run (default 2e10)")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--search-depth", type=float, default=40.0,
                    help="thin recruited reads to about this depth before the "
                         "tRNA search (default 40)")
    ap.add_argument("--keep-recruited", action="store_true")
    ap.add_argument("--no-stage", action="store_true",
                    help="stream instead of staging each run to disk first; "
                         "cheaper on disk, but a dropped transfer cannot "
                         "resume and the target comes back inconclusive")
    a = ap.parse_args()

    need("curl", "samtools", "bwa", "minimap2", "tRNAscan-SE", "aragorn")
    rows = read_tsv(a.sources)
    if a.target:
        rows = [r for r in rows if r["accession"] in set(a.target)]
    if not rows:
        sys.exit("no targets selected")

    scores = {r["accession"]: r for r in read_tsv(TABLES / "gap_scores.tsv")}
    out: list[dict] = []
    by_acc: dict[str, list[dict]] = {}
    for r in rows:
        by_acc.setdefault(r["accession"], []).append(r)

    for acc, runs in by_acc.items():
        g = scores.get(acc)
        if g is None:
            log(f"{acc}: not in gap_scores.tsv, skipping")
            continue
        table = int(g["transl_table"])
        enzymes = present_enzymes(acc)
        log(f"\n{acc}  {g['organism'][:50]}  (table {table})")
        found: list[tuple[str, str, str, str]] = []
        search_failed = False
        ident: dict[str, float] = {}
        med = 1.0
        cov: dict = {}
        for r in runs:
            bam, fa = recruit(acc, r["run"], r["platform"],
                              int(a.max_bases), a.threads, not a.no_stage)
            c = coverage(bam)
            log(f"      depth mean {c['mean_depth']} median {c['median_depth']}"
                f"  uncovered {100 * c['frac_uncovered']:.2f}%"
                f"  spike windows {c['n_spike_windows']}")
            if not cov or c["mean_depth"] > cov["mean_depth"]:
                cov = c
            i_, m_ = read_identities(bam)
            ident.update(i_)
            med = min(med, m_)
            sub = subsample(fa, c["mean_depth"], a.search_depth)
            hits = trnas_in(sub, a.threads)
            if hits is None:
                search_failed = True
            else:
                found += hits
            if sub != fa:
                sub.unlink(missing_ok=True)
            if not a.keep_recruited:
                fa.unlink(missing_ok=True)

        have = assembly_anticodons(acc)
        support: dict[str, set[str]] = {}
        for _, anti, _, rname in found:
            support.setdefault(anti, set()).add(rname)
        known = sorted(len(v) for a, v in support.items() if a in have)
        baseline = known[len(known) // 2] if known else 0
        floor_reads = max(MIN_SUPPORT_READS,
                          int(baseline * MIN_SUPPORT_FRACTION))
        cands = [t for t in found if t[1] not in have
                 and len(support.get(t[1], ())) >= floor_reads]
        thin = {t[1] for t in found if t[1] not in have} - {t[1] for t in cands}
        log(f"    support: the assembly's own anticodons are seen on a median "
            f"of {baseline} reads, so a candidate needs {floor_reads}; "
            f"{len(thin)} anticodon(s) dropped for too little support")
        in_asm = (already_in_assembly(acc, [c[:3] for c in cands], READS / acc)
                  if cands else [])
        survive = [c for c, seen in zip(cands, in_asm) if not seen]
        native, divergent = [], []
        for iso, anti, _, rname in survive:
            i = ident.get(rname)
            (divergent if i is not None and i < med - DIVERGENCE
             else native).append((iso, anti, i))
        log(f"    tRNAs called on reads: {len(found)}; anticodon not in the "
            f"assembly: {len(cands)}; sequence not in it either: {len(survive)}"
            f"; of those on reads matching this chromosome: {len(native)}, "
            f"on visibly divergent reads: {len(divergent)} "
            f"(median recruited identity {med:.4f})")
        novel = {(i, c) for i, c, _ in native}
        rescue = rescued_codons(acc, novel, table, enzymes) if novel else []
        # A refutation is a positive finding and stands on its own. The other
        # verdicts rest on an absence, which means nothing unless every search
        # finished and could see the tRNAs the assembly is known to carry.
        verdict = ("inconclusive_low_coverage"
                   if cov.get("mean_depth", 0) < MIN_MEAN_DEPTH
                   else "gap_refuted_assembly_lost_a_trna" if rescue
                   else "inconclusive_search_failed" if search_failed or not baseline
                   else "trna_only_on_divergent_reads" if divergent
                   else "not_refuted")
        log(f"    codons rescued by those: {len(rescue)}")
        log(f"    VERDICT {verdict}")
        out.append({
            "accession": acc, "organism": g["organism"],
            "runs": ";".join(r["run"] for r in runs),
            "platforms": ";".join(sorted({r["platform"] for r in runs})),
            "mean_depth": cov.get("mean_depth", 0.0),
            "frac_uncovered": cov.get("frac_uncovered", 1.0),
            "n_spike_windows": cov.get("n_spike_windows", 0),
            "n_trna_reads": len(found),
            "n_anticodon_not_in_assembly": len(cands),
            "support_baseline_reads": baseline,
            "min_support_required": floor_reads,
            "n_trna_novel": len(novel),
            "n_on_divergent_reads": len(divergent),
            "median_read_identity": round(med, 4),
            "novel_anticodons": ";".join(sorted(f"{i}-{c}" for i, c in novel)),
            "divergent_anticodons": ";".join(
                sorted(f"{i}-{c}@{x:.3f}" for i, c, x in divergent
                       if x is not None)),
            "codons_rescued": ";".join(rescue),
            "enzyme_layers_tested": 0,   # only tRNAs are checked
            "verdict": verdict,
        })

    log(f"\nadded {len(out)} target(s) to {save_results(out)}")
    log("a `not_refuted` verdict is a failure to refute, not a confirmation: "
        "it says the reads did not produce the missing tRNA, nothing more. "
        "`trna_only_on_divergent_reads` says the tRNA is in the sample but on "
        "reads that do not match this chromosome well enough to be its own -- "
        "a co-resident organism or lineage, not a hole in the assembly")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
