#!/usr/bin/env python3
"""Regression tests: repeatable tier G deletions and the read check's results.

Usage:
    python -I scripts/test_fixes.py
"""
from __future__ import annotations

import importlib.util
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
tmp = tempfile.TemporaryDirectory()
os.environ["TGAP_RESULTS"] = tmp.name
sys.path.insert(0, str(HERE))
from common import TABLES, write_tsv  # noqa: E402

FAILED = []


def check(label: str, ok: bool) -> None:
    print(f"  {'ok  ' if ok else 'FAIL'} {label}")
    if not ok:
        FAILED.append(label)


def load(name: str):
    spec = importlib.util.spec_from_file_location(name.replace(".", "_"), HERE / name)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# --- tier G: the same genomes on every run -------------------------------
with tempfile.TemporaryDirectory() as td:
    seq = "".join("ACGT"[(i * 7 + i // 997) % 4] for i in range(200_000))
    outputs = []
    for attempt in range(2):            # two separate processes, two hash seeds
        root = Path(td) / str(attempt)
        for acc in ("GCF_000005845.2", "GCF_000331975.1"):
            d = root / "genomes" / acc / "ncbi_dataset" / "data" / acc
            d.mkdir(parents=True)
            (d / f"{acc}_genomic.fna").write_text(f">c\n{seq}\n")
        (root / "tables").mkdir()
        (root / "tables" / "genome_tiers.tsv").write_text("accession\ttier\nX\tD\n")
        subprocess.run([sys.executable, "-I", str(HERE / "build_tier_g.py"), "--fresh"],
                       check=True, capture_output=True,
                       env={**os.environ, "TGAP_RESULTS": str(root)})
        outputs.append({p.name: p.read_text()
                        for p in sorted(root.glob("genomes/TIERG_*/**/*.fna"))})
    check("tier G builds 30 genomes", len(outputs[0]) == 30)
    check("tier G is identical between two runs", outputs[0] == outputs[1])

# --- step 11: TadA decides whether an A34 tRNA rescues anything -----------
step11 = load("11_read_validation.py")
TABLES.mkdir(parents=True, exist_ok=True)
write_tsv(TABLES / "trna_calls.tsv",
          [{"accession": "X", "isotype": "Met", "anticodon": "CAT"}])
extra = {("Arg", "ACG")}
for name, tada, expected in (("present", "confident", ["CGA", "CGC", "CGT"]),
                             ("absent", "absent", [])):
    write_tsv(TABLES / "gene_calls_resolved.tsv",
              [{"accession": "X", "gene": "tadA", "call": tada}])
    enzymes = step11.present_enzymes("X")
    got = step11.rescued_codons("X", extra, 11, enzymes)
    check(f"TadA {name}: tRNA-Arg(ACG) rescues {expected or 'nothing'}", got == expected)

# --- step 11: a search that did not finish says so -------------------------
real_run = subprocess.run
for name, exc in (("time-out", subprocess.TimeoutExpired("tRNAscan-SE", 1)),
                  ("crash", subprocess.CalledProcessError(1, "tRNAscan-SE", stderr="x"))):
    def fail(*args, _exc=exc, **kwargs):
        raise _exc
    subprocess.run = fail
    got = step11.trnas_in(Path(tmp.name) / "reads.fasta", 1)
    subprocess.run = real_run
    check(f"tRNA search {name} is reported as not done", got is None)

# --- step 11: one job per target must not erase the others ----------------
write_tsv(TABLES / "gap_scores.tsv",
          [{"accession": acc, "organism": acc, "transl_table": 11} for acc in ("X", "Y")])
sources = Path(tmp.name) / "sources.tsv"
write_tsv(sources, [{"accession": acc, "run": f"run{acc}", "platform": "illumina"}
                    for acc in ("X", "Y")])
step11.need = lambda *tools: None          # no external tools or downloads
step11.recruit = lambda acc, *a: (Path(tmp.name) / "x.bam", Path(tmp.name) / "x.fa")
step11.coverage = lambda bam: {"mean_depth": 50.0, "median_depth": 50.0,
                               "frac_uncovered": 0.0, "n_spike_windows": 0}
step11.read_identities = lambda bam: ({}, 1.0)
step11.subsample = lambda fa, depth, want: fa
step11.trnas_in = lambda fa, threads: []
argv = sys.argv
for acc in ("X", "Y"):                     # two separate runs, as two jobs would be
    sys.argv = ["11", "--target", acc, "--sources", str(sources)]
    step11.main()
sys.argv = argv
table = step11.read_tsv(TABLES / "read_validation.tsv")
check("read check keeps the earlier target's row",
      sorted(r["accession"] for r in table) == ["X", "Y"])
check("read check does not claim an enzyme test",
      [r["enzyme_layers_tested"] for r in table if r["accession"] == "Y"] == ["0"])

# --- step 11: a search that did not work is not a pass --------------------
def verdict_for(search_result) -> str:
    step11.trnas_in = lambda fa, threads: search_result
    sys.argv = ["11", "--target", "X", "--sources", str(sources)]
    step11.main()
    sys.argv = argv
    return next(r["verdict"] for r in step11.read_tsv(TABLES / "read_validation.tsv")
                if r["accession"] == "X")


own = [("Met", "CAT", "ACGT" * 20, f"read{i}") for i in range(10)]
check("own tRNAs seen and nothing new: not_refuted", verdict_for(own) == "not_refuted")
check("failed search is inconclusive",
      verdict_for(None) == "inconclusive_search_failed")
check("search that sees none of the genome's tRNAs is inconclusive",
      verdict_for([]) == "inconclusive_search_failed")

print(f"{len(FAILED)} failure(s)")
sys.exit(1 if FAILED else 0)
