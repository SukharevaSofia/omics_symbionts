"""Shared helpers: paths, resilient downloads, genome table I/O."""
from __future__ import annotations

import csv
import json
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CONFIG = ROOT / "config"
RESULTS = Path(os.environ.get("TGAP_RESULTS", ROOT / "results"))
REFDATA = Path(os.environ.get("TGAP_REFDATA", RESULTS / "refdata"))

GENOMES = RESULTS / "genomes"
SHARDS = RESULTS / "shards"
ANNOT = RESULTS / "annot"
TRNA = RESULTS / "trna"
HMMOUT = RESULTS / "hmm"
TABLES = RESULTS / "tables"
FIGURES = ROOT / "figures"

for _d in (RESULTS, REFDATA, GENOMES, SHARDS, ANNOT, TRNA, HMMOUT, TABLES, FIGURES):
    _d.mkdir(parents=True, exist_ok=True)


def shard(kind: str, acc: str) -> Path:
    """Per-genome output file for a step running under `--accession`.

    Per-genome steps must NEVER read-modify-write a shared table. Under a SLURM
    array a hundred tasks do that concurrently and silently corrupt or truncate it:
    each task reads the table, appends its own row, and writes the whole thing back,
    so the last writer wins and every row written during its read window is lost.
    Each task writes its own shard instead, and `collect.py` merges them once the
    array has finished.
    """
    d = SHARDS / kind
    d.mkdir(parents=True, exist_ok=True)
    return d / f"{acc}.tsv"


def merge_shards(kind: str) -> list[dict]:
    d = SHARDS / kind
    rows: list[dict] = []
    if not d.is_dir():
        return rows
    for p in sorted(d.glob("*.tsv")):
        rows.extend(read_tsv(p))
    return rows


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


CHUNK = 16 * 1024 * 1024
FETCH_WORKERS = 4


def _headers(text: str) -> dict[str, str]:
    """Headers of the last response in a curl dump (redirects precede it)."""
    h: dict[str, str] = {}
    for line in text.splitlines():
        if line.startswith("HTTP/"):
            h = {"status": line.split()[1]}
        elif ":" in line:
            k, v = line.split(":", 1)
            h[k.strip().lower()] = v.strip()
    return h


def remote_version(url: str) -> tuple[int, str] | None:
    """(size, Last-Modified), or None if the server will not give both."""
    r = subprocess.run(
        ["curl", "-sIL", "--connect-timeout", "30", "--max-time", "120", url],
        capture_output=True, text=True,
    )
    h = _headers(r.stdout)
    if h.get("status") != "200" or not h.get("content-length", "").isdigit():
        return None
    return (int(h["content-length"]), h["last-modified"]) if "last-modified" in h else None


def _fetch_chunk(url: str, part: Path, lo: int, hi: int, size: int, stamp: str,
                 tries: int) -> None:
    """Fetch bytes lo..hi, accepting them only from the pinned file version."""
    if part.exists() and part.stat().st_size == hi - lo + 1:
        return
    tmp, hdr = part.with_suffix(".tmp"), part.with_suffix(".hdr")
    why = ""
    for attempt in range(1, tries + 1):
        r = subprocess.run(
            ["curl", "-sSL", "--connect-timeout", "30", "--speed-limit", "1024",
             "--speed-time", "60", "-r", f"{lo}-{hi}", "-D", str(hdr),
             "-o", str(tmp), url], capture_output=True, text=True)
        h = _headers(hdr.read_text()) if hdr.exists() else {}
        got = tmp.stat().st_size if tmp.exists() else 0
        same = (h.get("content-range") == f"bytes {lo}-{hi}/{size}"
                and h.get("last-modified") == stamp)
        if r.returncode == 0 and same and got == hi - lo + 1:
            tmp.replace(part)
            hdr.unlink(missing_ok=True)
            return
        why = (f"curl rc={r.returncode}, {got}/{hi - lo + 1} bytes, "
               f"range={h.get('content-range')}, modified={h.get('last-modified')}")
        time.sleep(min(2 * attempt, 20))
    raise RuntimeError(f"bytes {lo}-{hi} of {url} failed {tries} times: {why}")


def fetch(url: str, dest: Path, *, tries: int = 6, min_bytes: int = 1) -> Path:
    """Download with retries; large files in parallel, version-pinned chunks.

    NCBI resets connections intermittently and sustains only ~200 kB/s on each, so
    timeouts are on stalls rather than total time, and a large file is fetched as
    independent ranges that survive a failed run.

    Every chunk must report the size and Last-Modified seen at the start. The
    summaries are rebuilt daily and NCBI's mirrors do not switch together: a plain
    `curl -C -` resume once joined 312 MB of one GenBank summary to the remainder of
    another, and only a comparison with the live file showed it.
    """
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")

    version = remote_version(url)
    if version and version[0] > CHUNK:
        size, stamp = version
        if size < min_bytes:
            raise RuntimeError(f"{url} is only {size} bytes, expected >= {min_bytes}")
        tag = "".join(c for c in f"{size}_{stamp}" if c.isalnum() or c == "_")
        root = dest.with_suffix(dest.suffix + ".chunks")
        for old in root.glob("*"):
            if old.name != tag:
                shutil.rmtree(old)           # chunks of a superseded version
        d = root / tag
        d.mkdir(parents=True, exist_ok=True)
        spans = [(lo, min(lo + CHUNK, size) - 1) for lo in range(0, size, CHUNK)]
        parts = [d / f"{i:05d}" for i in range(len(spans))]
        log(f"  downloading {size / 1e6:.0f} MB in {len(spans)} chunks ({stamp}): {url}")
        with ThreadPoolExecutor(FETCH_WORKERS) as ex:
            jobs = [ex.submit(_fetch_chunk, url, p, lo, hi, size, stamp, tries)
                    for p, (lo, hi) in zip(parts, spans)]
            for i, j in enumerate(as_completed(jobs), 1):
                j.result()
                if i % 20 == 0:
                    log(f"    {i}/{len(spans)} chunks")
        with open(tmp, "wb") as out:
            for p in parts:
                with open(p, "rb") as fh:
                    shutil.copyfileobj(fh, out)
        if tmp.stat().st_size != size:
            raise RuntimeError(f"assembled {tmp.stat().st_size} of {size} bytes: {url}")
        tmp.replace(dest)
        shutil.rmtree(root)
        return dest

    for attempt in range(1, tries + 1):      # small file: always from byte zero
        r = subprocess.run(
            ["curl", "-sSL", "--connect-timeout", "30", "--speed-limit", "1024",
             "--speed-time", "60", "-o", str(tmp), url], capture_output=True, text=True)
        got = tmp.stat().st_size if tmp.exists() else 0
        if r.returncode == 0 and got >= min_bytes:
            tmp.replace(dest)
            return dest
        log(f"  fetch attempt {attempt}/{tries} failed (curl rc={r.returncode}, "
            f"{got} bytes): {url}")
        time.sleep(min(5 * attempt, 30))
    tmp.unlink(missing_ok=True)
    raise RuntimeError(f"could not download after {tries} tries: {url}")


def read_tsv(path: Path) -> list[dict]:
    """Read a TSV, skipping blank lines and '#' comments.

    The config tables carry notes about why a row is what it is -- which
    accession a name was checked against, why a genome is out of scope. Without
    this, those notes would be parsed as data and the fetcher would try to
    download an accession called '#'.
    """
    with open(path, newline="") as fh:
        lines = [ln for ln in fh if ln.strip() and not ln.lstrip().startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fields: list[str] | None = None) -> None:
    """Write rows as TSV, with the column set taken from EVERY row, not the first.

    Taking fieldnames from rows[0] silently drops columns that the first row
    happens not to carry. In the 354-genome run this deleted the core-set codon
    columns (L1_*_core_*) and `undecodable_codons` from gap_scores.tsv for all 354
    genomes, because the top-ranked row was a plasmid-only record with no core
    proteins -- and the core-set gap is the annotation-independent anchor for the
    headline claim (PLAN.md 2.2f). The table looked complete; the anchor was gone.
    """
    if not rows:
        log(f"  WARNING: no rows for {path}")
        return
    if fields is None:
        fields = list(dict.fromkeys(k for r in rows for k in r))
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t",
                           extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows)
    log(f"  wrote {path.relative_to(ROOT) if path.is_relative_to(ROOT) else path}"
        f"  ({len(rows)} rows)")


def genome_table() -> list[dict]:
    p = TABLES / "genome_tiers.tsv"
    if not p.exists():
        sys.exit("genome_tiers.tsv missing -- run 00_fetch_genomes.py first")
    return read_tsv(p)


def asm_dir(acc: str) -> Path:
    return GENOMES / acc / "ncbi_dataset" / "data" / acc


def genome_fna(acc: str) -> Path:
    d = asm_dir(acc)
    hits = [p for p in d.glob("*_genomic.fna") if "cds_from" not in p.name]
    if not hits:
        raise FileNotFoundError(f"no genomic fna for {acc}")
    return hits[0]


MIN_CHECKM_COMPLETENESS = 95.0


def assembly_quality(acc: str) -> dict:
    """What NCBI records about how complete this assembly is.

    A decoding gap is an absence, and an absence is only evidence when the
    sequence it would sit in was actually recovered. An assembly CheckM scores
    below complete is missing genes for a reason that has nothing to do with the
    biology under study -- and tRNA genes are short, repetitive and among the
    first things a fragmented assembly loses. NCBI's own 'missing tRNA genes'
    note says so directly.

    'Derived from metagenome' is NOT one of those reasons, though an earlier
    version of this function treated it as one. It records how the DNA was
    obtained, not how complete the result is: long-read metagenome assemblers
    (Flye, myloasm, hifiasm-meta) routinely close a single circular chromosome
    straight out of a sample. Every one of the 528 metagenome-derived genomes in
    this cohort is at Complete Genome level and 514 carry a single contig,
    because the download step asked for complete genomes only -- so used alone
    the note disqualified genomes that nothing is actually missing from. It is
    still recorded, and it still disqualifies an assembly that is NOT closed,
    where the binning really can have dropped sequence.

    These flags do not remove a genome from the cohort. They decide whether its
    gap can be offered as a claim about an organism, or only as a property of a
    sequence file.
    """
    p = GENOMES / acc / "ncbi_dataset" / "data" / "assembly_data_report.jsonl"
    out = {"is_mag": 0, "ncbi_missing_trna": 0, "checkm_completeness": "",
           "checkm_contamination": "", "assembly_level": "", "n_contigs": "",
           "closed": 0, "assembly_quality_ok": 1, "assembly_quality_strict": 1}
    if not p.exists():
        return out
    try:
        rec = json.loads(p.read_text().splitlines()[0])
    except (ValueError, IndexError):
        return out
    info = rec.get("assemblyInfo", {}) or {}
    stats = rec.get("assemblyStats", {}) or {}
    checkm = rec.get("checkmInfo", {}) or {}
    notes = info.get("genomeNotes") or []
    out["is_mag"] = int("derived from metagenome" in notes)
    out["ncbi_missing_trna"] = int("missing tRNA genes" in notes)
    out["assembly_level"] = info.get("assemblyLevel", "")
    n_contigs = stats.get("numberOfContigs")
    out["n_contigs"] = "" if n_contigs is None else int(n_contigs)
    comp = checkm.get("completeness")
    out["checkm_completeness"] = "" if comp is None else round(float(comp), 2)
    cont = checkm.get("contamination")
    out["checkm_contamination"] = "" if cont is None else round(float(cont), 2)
    # A single contig at Complete Genome level is a closed chromosome: there is
    # no unrecovered sequence for a missing tRNA to be hiding in, so provenance
    # stops mattering. Anything less and 'derived from metagenome' still counts.
    out["closed"] = int(out["assembly_level"] == "Complete Genome"
                        and n_contigs == 1)
    # CheckM is not interpretable for a reduced genome, and this cohort shows it
    # directly: all 13 genomes under 300 kb are closed single-contig chromosomes
    # and all 13 score under 95% (median 30.8%), because the universal markers
    # CheckM counts are genes these organisms have genuinely lost. Ca. Uzinura
    # diaspidicola, the zero-gap genome tier G deletes sequence from, scores
    # 44.6%. So where an assembly is closed, closure decides and CheckM is not
    # consulted; where it is not closed, CheckM is the right instrument and the
    # old rule stands. NCBI's "missing tRNA genes" note disqualifies either way:
    # it is a direct statement about the features this project measures.
    # `assembly_quality_strict` keeps the pre-2026-12-23 rule so 08_stats can
    # report how much the change is worth -- it loosens the gate, so the effect
    # has to stay visible rather than be taken on trust.
    out["assembly_quality_ok"] = int(
        not out["ncbi_missing_trna"]
        and (out["closed"]
             or (not out["is_mag"]
                 and (comp is None or float(comp) >= MIN_CHECKM_COMPLETENESS)))
    )
    out["assembly_quality_strict"] = int(
        not out["is_mag"]
        and not out["ncbi_missing_trna"]
        and (comp is None or float(comp) >= MIN_CHECKM_COMPLETENESS)
    )
    return out


def run(cmd: list[str], **kw) -> subprocess.CompletedProcess:
    r = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if r.returncode != 0:
        raise RuntimeError(
            f"command failed: {' '.join(cmd[:6])}...\n{r.stderr[-2000:]}"
        )
    return r
