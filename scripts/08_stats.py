"""Step 08 -- controls, regression, residual outliers.

The ranking in gap_scores.tsv answers "which genome has the biggest gap", which is
mostly a restatement of "which genome is smallest". The interesting question is
*which genomes have a larger gap than their degree of reduction predicts*, so the
outlier set comes from regression residuals, not raw rank. That also normalises away
H1 automatically.

Three gates run before anything is called an outlier:

  1. tier D (free-living) must score ~0, or the pipeline is broken
  2. the tier E floor (fragmented E. coli) bounds what assembly quality alone invents
  3. an outlier must still have an intact ribosome -- a genome whose own translation
     apparatus is collapsing is dying, not being supplied from outside
  4. an outlier is `supported` only if its assembly could not have invented the
     absence: a closed chromosome or at least not metagenome-derived, not flagged
     by NCBI as missing tRNA genes, and complete by CheckM where CheckM ran.
     "Derived from metagenome" on a single-contig Complete Genome is provenance,
     not incompleteness, and no longer disqualifies on its own -- see
     common.assembly_quality. Flagged genomes stay in the table and keep their
     z-score -- they are not errors, they are simply not evidence on their own.
     A flagged genome can still clear the bar the other way: tier G measures what
     incompleteness alone invents, and a gap above that ceiling is one that
     missing sequence cannot explain (`exceeds_incompleteness`).

Usage:
    python -I scripts/08_stats.py
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from common import TABLES, log, read_tsv, write_tsv  # noqa: E402

CONTROL_TOLERANCE = 0.01   # tier D hard gap must stay below this
MIN_CORE_PROTEINS = 25     # ribosome-intactness gate for outlier status


def ols(xs: list[float], ys: list[float]) -> tuple[float, float]:
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx if sxx else 0.0
    return slope, my - slope * mx


def main() -> None:
    rows = read_tsv(TABLES / "gap_scores.tsv")
    for r in rows:
        for k in list(r):
            # Only the numeric score columns. A prefix test also caught
            # L2_missing / L3_missing / L4_missing -- text lists of gene symbols --
            # and overwrote every one of them with 0.0 in outliers.tsv, so the
            # export silently lost the mechanism behind each score.
            if k.startswith("L1_") or k in (
                "L2", "L3", "L4", "L3_decode_gating", "composite"
            ):
                try:
                    r[k] = float(r[k])
                except (ValueError, TypeError):
                    r[k] = 0.0
        r["n_cds"] = int(r["n_cds"] or 0)
        r["n_core_proteins"] = int(r["n_core_proteins"] or 0)

    gapkey = "L1_hard_whole_all"

    # Gate 1 -- free-living controls.
    ctrl = [r for r in rows if r["tier"] == "D"]
    if ctrl:
        worst = max(ctrl, key=lambda r: r[gapkey])
        log(f"CONTROL GATE: tier D n={len(ctrl)}, "
            f"max hard gap={worst[gapkey]:.4f} ({worst['organism'][:40]})")
        if worst[gapkey] > CONTROL_TOLERANCE:
            log("  *** FAIL: a free-living genome has a real decoding gap. "
                "Fix the pipeline before reading any result below. ***")
        else:
            log("  PASS")
    else:
        log("CONTROL GATE: no tier D genomes present -- cannot validate")

        # Per-layer control baseline. L1 and L2 are gated above; L3 and L4 are
        # not, and they do not come out at zero. `validated_genes` keeps a model
        # if ANY ONE tier-D genome carries it, so the L3/L4 denominators include
        # models that work in some lineages and not others -- `arfA`, `cca` and
        # `rnd` are the usual offenders. A reduced genome's L3/L4 must therefore
        # be read against this baseline, not against zero.
        log("CONTROL BASELINE per layer (tier D, mean / max):")
        for layer in ("L1_hard_whole_all", "L2", "L3", "L4"):
            vals = [r[layer] for r in ctrl]
            worst_ctrl = max(ctrl, key=lambda r: r[layer])
            log(f"  {layer:18} mean={sum(vals)/len(vals):.3f}  "
                f"max={max(vals):.3f} ({worst_ctrl['organism'][:34]})")

    # Gate 1b -- a decoding gap presupposes a ribosome. NCBI labels plasmid-only
    # assembly records "Complete Genome", and under the tier-A size cut they look
    # like the most reduced genomes in the set while scoring L1 = L2 = 1.00 purely
    # because they encode no translation apparatus at all.
    junk = [r for r in rows if r["tier"] in ("A", "B", "C")
            and not int(r.get("ribosome_intact", 1))]
    if junk:
        log(f"\nEXCLUDED {len(junk)} record(s) with <{MIN_CORE_PROTEINS} core "
            "ribosomal proteins -- plasmid-only assembly records, not genomes:")
        for r in sorted(junk, key=lambda r: r["organism"])[:15]:
            log(f"  {r['accession']:18} {r['organism'][:40]:42} "
                f"{int(r['genome_bp'])//1000:>5} kb  tier {r['tier']}")

    # Gate 2 -- artifact floor from the fragmented controls.
    tierE = [r for r in rows if r["tier"] == "E"]
    floor = max((r[gapkey] for r in tierE), default=0.0)
    log(f"ARTIFACT FLOOR (tier E): {floor:.4f}"
        + ("" if tierE else "  [tier E not built -- floor unknown, treat as 0]"))

    # Regression over the reduced genomes only.
    study = [r for r in rows if r["tier"] in ("A", "B", "C") and r["n_cds"] > 0
             and int(r.get("ribosome_intact", 1))]
    if len(study) < 5:
        log("too few study genomes for regression; writing ranking only")
        write_tsv(TABLES / "outliers.tsv", study)
        return

    xs = [math.log10(r["n_cds"]) for r in study]
    ys = [r[gapkey] for r in study]
    slope, intercept = ols(xs, ys)
    resid = [y - (slope * x + intercept) for x, y in zip(xs, ys)]
    sd = (sum(e * e for e in resid) / len(resid)) ** 0.5

    log(f"regression: {gapkey} = {slope:.4f}*log10(n_cds) + {intercept:.4f}  "
        f"(residual sd {sd:.4f}, n={len(study)})")
    if slope < 0:
        log("  H1 supported: gap increases as gene count falls")
    else:
        log("  H1 NOT supported -- check the pipeline before interpreting")

    # Tier G -- how much gap incompleteness alone invents, measured instead of
    # argued about. Genomes with a true gap of zero, with sequence deleted down to
    # a known fraction. The ceiling taken forward is the worst case from the small
    # source, because every candidate is small and a missing tRNA gene costs a
    # 263 kb genome far more than it costs E. coli.
    tierg = [r for r in rows if r["tier"] == "G"]
    g_ceiling = 0.0
    if tierg:
        buckets: dict[tuple[str, str], list[float]] = {}
        for r in tierg:
            parts = r["accession"].split("_")
            buckets.setdefault((parts[1], parts[2]), []).append(r[gapkey])
        log("\nincompleteness control (tier G): gap invented by missing sequence")
        for (src, lvl), vals in sorted(buckets.items(),
                                       key=lambda kv: (kv[0][0], -len(kv[0][1]), kv[0][1])):
            label = {"5845": "E. coli 4.6 Mb", "1975": "Uzinura 263 kb"}.get(src, src)
            log(f"  {label:18s} {lvl:>6s} recovered: "
                f"mean {sum(vals) / len(vals):.4f}  max {max(vals):.4f}  n={len(vals)}")
        small = [v for (src, _), vals in buckets.items() if src == "1975" for v in vals]
        g_ceiling = max(small or [v for vals in buckets.values() for v in vals])
        log(f"  ceiling used for the evidence call: {g_ceiling:.4f} "
            "(worst case, small genome, 70% recovered)")

    for r, e in zip(study, resid):
        r["residual"] = round(e, 5)
        r["residual_z"] = round(e / sd, 3) if sd else 0.0
        r["above_floor"] = int(r[gapkey] > floor)
        r["ribosome_intact"] = int(r["n_core_proteins"] >= MIN_CORE_PROTEINS)
        r["outlier"] = int(
            r["residual_z"] >= 2.0 and r["above_floor"] and r["ribosome_intact"]
        )
        # Gate 4. Kept separate from `outlier` so the ranking stays visible and
        # the reason for doubt is attached to the row rather than applied silently.
        r["evidence"] = (
            "none" if not r["outlier"]
            else "supported" if int(r.get("assembly_quality_ok", 1))
            else "exceeds_incompleteness" if r[gapkey] > g_ceiling
            else "assembly_limited"
        )

    study.sort(key=lambda r: -r["residual_z"])
    write_tsv(TABLES / "outliers.tsv", study)

    picks = [r for r in study if r["outlier"]]
    supported = [r for r in picks if r["evidence"] == "supported"]
    log(f"\n{len(picks)} outlier(s): gap above prediction, above the artifact floor, "
        f"ribosome intact -- of which {len(supported)} on an assembly complete "
        "enough for the absence to mean anything")
    for r in picks[:20]:
        why = []
        if int(r.get("is_mag", 0)) and not int(r.get("closed", 0)):
            why.append("MAG, not closed")
        if int(r.get("ncbi_missing_trna", 0)):
            why.append("NCBI: missing tRNA genes")
        if r.get("checkm_completeness") not in ("", None) \
                and float(r["checkm_completeness"]) < 95:
            why.append(f"CheckM {float(r['checkm_completeness']):.0f}%")
        log(f"  z={r['residual_z']:+.2f}  {gapkey}={r[gapkey]:.3f}  "
            f"L2={r['L2']:.2f} L3={r['L3']:.2f} L4={r['L4']:.2f}  "
            f"{r['organism'][:42]:44s} "
            f"{'SUPPORTED' if r['evidence'] == 'supported' else '[' + '; '.join(why) + ']'}")

    # The same question asked of the cohort as a whole: how much of what sits above
    # the floor is an assembly artifact rather than an organism?
    above = [r for r in study if r["above_floor"] and r["ribosome_intact"]]
    clean = [r for r in above if int(r.get("assembly_quality_ok", 1))]
    log(f"\nabove the floor: {len(above)} genome(s), {len(clean)} of them on an "
        f"assembly with no completeness flag "
        f"({len(above) - len(clean)} unclosed MAG / incomplete / NCBI-flagged)")
    closed_mag = [r for r in above if int(r.get("is_mag", 0))
                  and int(r.get("closed", 0))]
    log(f"  of those, {len(closed_mag)} are closed single-contig chromosomes "
        "assembled from a metagenome: provenance only, no missing sequence")
    # The gate was loosened on 23 Dec (see common.assembly_quality). It is only
    # honest to say what that is worth, since it moves genomes in the direction
    # the hypothesis wants, so both counts are reported every run.
    strict = [r for r in picks if int(r.get("assembly_quality_strict", 1))]
    log(f"\nsensitivity to the assembly gate: {len(supported)} of {len(picks)} "
        f"outliers are `supported` under the closure-aware rule, "
        f"{len(strict)} under the stricter pre-23-Dec rule that failed every "
        "metagenome-derived genome and trusted CheckM on reduced ones")

    # Phylogenetic non-independence. Species-level deduplication still leaves
    # genera represented many times over (Mycoplasma, Rickettsia, Buchnera), and the
    # regression treats every genome as an independent draw. If the slope survives
    # collapsing to one genome per genus, it is not an artifact of which clades
    # happen to be heavily sequenced.
    by_genus: dict[str, list[dict]] = {}
    for r in study:
        by_genus.setdefault((r["organism"] or r["species"]).split()[:2][-1]
                            if (r["organism"] or "").startswith("Candidatus")
                            else (r["organism"] or r["species"]).split()[0], []).append(r)
    reps = [max(v, key=lambda r: r["n_cds"]) for v in by_genus.values()]
    if len(reps) >= 5:
        gx = [math.log10(r["n_cds"]) for r in reps]
        gy = [r[gapkey] for r in reps]
        gslope, _ = ols(gx, gy)
        log(f"genus-level check: {len(reps)} genera, slope {gslope:.4f} "
            f"(all-genome slope {slope:.4f})")
        if slope and gslope / slope < 0.5:
            log("  *** slope collapses when genera are weighted equally -- the trend "
                "is driven by over-sequenced clades, not by reduction ***")
        else:
            log("  slope holds at genus level")

    # H4 -- which layer is lost first.
    log("\nlayer loss by tier (mean fraction missing; ribosome-bearing records only):")
    log(f"  {'tier':5} {'n':>4} {'L1_hard':>8} {'L2':>6} {'L3':>6} {'L4':>6}")
    for t in ("D", "C", "B", "A"):
        sub = [r for r in rows if r["tier"] == t
               and int(r.get("ribosome_intact", 1))]
        if not sub:
            continue
        m = lambda k: sum(r[k] for r in sub) / len(sub)  # noqa: E731
        log(f"  {t:5} {len(sub):4d} {m(gapkey):8.4f} {m('L2'):6.3f} "
            f"{m('L3'):6.3f} {m('L4'):6.3f}")


if __name__ == "__main__":
    main()
