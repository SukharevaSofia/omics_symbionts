#!/usr/bin/env python3
"""How much does the gene re-check rule matter for the decoding gap?

Step 06 accepts a weak HMM hit (below 40% of the trusted cutoff) as "present" when the
protein is long enough. Only TadA and TilS change which codons are readable, so this
re-scores the cohort with such hits rejected for those two genes and compares.
Standard library only; reads the result tables, changes nothing.

Usage:
    python3 -I scripts/sensitivity.py [--tables DIR]
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from decoding import gap_report  # noqa: E402


def run(tables: Path) -> dict:
    def read(name: str) -> list[dict]:
        with open(tables / name, newline="") as fh:
            lines = [ln for ln in fh if ln.strip() and not ln.startswith("#")]
        return list(csv.DictReader(lines, delimiter="\t"))

    scores = {r["accession"]: r for r in read("gap_scores.tsv")}
    study = {a: r for a, r in scores.items()
             if r["tier"] in ("A", "B", "C") and int(r["ribosome_intact"])}
    codons = {r["accession"]: {k: int(v) for k, v in json.loads(r["whole_counts"]).items()}
              for r in read("codon_counts.tsv")}
    trnas = defaultdict(list)
    for r in read("trna_calls.tsv"):
        trnas[r["accession"]].append((r["isotype"], r["anticodon"]))
    calls = defaultdict(dict)
    for r in read("gene_calls_resolved.tsv"):
        calls[r["accession"]][r["gene"]] = r
    evidence = {(r["accession"], r["gene"]): r["evidence"] for r in read("rescue.tsv")}

    def weak(acc: str, gene: str) -> bool:
        c = calls[acc].get(gene)
        return bool(c) and c["call_raw"] == "absent" and c["call"] == "confident" \
            and evidence.get((acc, gene)) == "hmm_orf_length"

    def gap(acc: str, strict: bool) -> float:
        present = {g for g, c in calls[acc].items() if c["call"] == "confident"
                   and not (strict and g in ("tadA", "tilS") and weak(acc, g))}
        return gap_report(codons[acc], trnas[acc], table=int(scores[acc]["transl_table"]),
                          enzymes=present)["hard_gap"]

    floor = max(float(r["L1_hard_whole_all"]) for r in scores.values() if r["tier"] == "E")
    old = {a: float(r["L1_hard_whole_all"]) for a, r in study.items()}
    new = {a: gap(a, True) for a in study}

    def fit(g: dict) -> tuple[float, set]:
        xs = [math.log10(int(study[a]["n_cds"])) for a in study]
        ys = [g[a] for a in study]
        mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
        slope = (sum((x - mx) * (y - my) for x, y in zip(xs, ys))
                 / sum((x - mx) ** 2 for x in xs))
        res = {a: y - (slope * x + my - slope * mx) for a, x, y in zip(study, xs, ys)}
        sd = (sum(e * e for e in res.values()) / len(res)) ** 0.5
        return slope, {a for a in study if res[a] / sd >= 2 and g[a] > floor}

    changed = [a for a in study if abs(new[a] - old[a]) > 1e-4]
    slope_old, out_old = fit(old)
    slope_new, out_new = fit(new)
    return {
        "study": len(study),
        "reproduced": sum(abs(gap(a, False) - old[a]) <= 1e-4 for a in study),
        "at_floor": sum(v <= floor for v in old.values()),
        "at_floor_strict": sum(v <= floor for v in new.values()),
        "changed": len(changed),
        "max_increase_points": round(100 * max((new[a] - old[a] for a in changed), default=0), 1),
        "weak_tadA": sum(weak(a, "tadA") for a in study),
        "weak_tilS": sum(weak(a, "tilS") for a in study),
        "slope": round(slope_old, 4),
        "slope_strict": round(slope_new, 4),
        "outliers": len(out_old),
        "same_outliers": out_old == out_new,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    published = HERE.parent / "published" / "tables"
    ap.add_argument("--tables", type=Path,
                    default=published if published.exists() else HERE.parent / "results" / "tables")
    for key, value in run(ap.parse_args().tables).items():
        print(f"{key}\t{value}")


if __name__ == "__main__":
    main()
