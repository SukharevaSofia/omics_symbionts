"""Step 01 -- resolve target genes to HMMs, and ncRNAs to Rfam covariance models.

Two things this step exists to get right.

**Model choice is not first-match.** NCBIfam ships several models per gene symbol and
they are not interchangeable. For `ileS` the first match is NF040702.1, an
`exception` model for an N-acetyltransferase-domain-containing variant with a
sequence cutoff of 1999 -- it would miss every ordinary IleS. The curated full-length
equivalog TIGR00392.1 (cutoff 621) is the one we want. So models are ranked by
family_type, `exception` models are dropped, and ties go to the longest model.

**rnpB and ssrA have no HMM and never will.** They are non-coding RNAs. An
HMMER-only screen calls RNase P RNA absent in every genome including E. coli --
a 100% false-positive rate masquerading as a universal finding. They are fetched
as Rfam covariance models and searched with Infernal in step 04.

Usage:
    python -I scripts/01_fetch_models.py
"""
from __future__ import annotations

import argparse
import csv
import subprocess
import sys
import tarfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from common import CONFIG, REFDATA, TABLES, fetch, log, read_tsv, run, write_tsv  # noqa: E402

PGAP_TSV = "https://ftp.ncbi.nlm.nih.gov/hmm/current/hmm_PGAP.tsv"
PGAP_LIB = "https://ftp.ncbi.nlm.nih.gov/hmm/current/hmm_PGAP.HMM.tgz"
RFAM_CM = "https://rfam.org/family/{acc}/cm"

# Non-coding RNA components. These are the reason Infernal is a dependency.
NCRNA = {
    "rnpB": ["RF00010", "RF00011"],   # RNase P RNA, bacterial class A and B
    "ssrA": ["RF00023"],              # tmRNA
}

# Lower is better. `exception` models are narrow carve-outs with inflated cutoffs
# and are excluded outright.
TYPE_RANK = {
    "equivalog": 0, "PfamEq": 1, "subfamily": 2, "equivalog_domain": 3,
    "PfamAutoEq": 4, "hypoth_equivalog": 5, "subfamily_domain": 6,
    "hypoth_equivalog_domain": 7, "domain": 8, "superfamily": 9,
    "paralog": 10, "paralog_domain": 11, "repeat": 12, "signature": 13,
}
EXCLUDED_TYPES = {"exception"}

# Universal core gene set (PLAN.md 2.2f): present and reliably detectable in every
# genome in the study, so the core-set codon gap is annotation-independent.
CORE_PREFIXES = ("rpsA", "rpsB", "rpsC", "rpsD", "rpsE", "rpsF", "rpsG", "rpsH",
                 "rpsI", "rpsJ", "rpsK", "rpsL", "rpsM", "rpsN", "rpsO", "rpsP",
                 "rpsQ", "rpsR", "rpsS", "rpsT", "rpsU",
                 "rplA", "rplB", "rplC", "rplD", "rplE", "rplF", "rplI", "rplJ",
                 "rplK", "rplL", "rplM", "rplN", "rplO", "rplP", "rplQ", "rplR",
                 "rplS", "rplT", "rplU", "rplV", "rplW", "rplX", "rplY",
                 "tuf", "fusA", "rpoB", "rpoC")


def index_by_symbol(rows: list[dict]) -> dict[str, list[dict]]:
    idx: dict[str, list[dict]] = {}
    for r in rows:
        if (r.get("for_naming") or "").strip() != "Y":
            continue
        if (r.get("family_type") or "") in EXCLUDED_TYPES:
            continue
        syms = [(r.get("gene_symbol") or "").strip()]
        syms += [s.strip() for s in (r.get("gene_synonyms") or "").split(",")]
        for s in syms:
            if s:
                idx.setdefault(s, []).append(r)
    return idx


MAX_MODELS_PER_GENE = 4


def top_models(cands: list[dict]) -> list[dict]:
    """Up to MAX_MODELS_PER_GENE models, best family_type first -- but never
    restricted to a single tier.

    `alaS` resolves to two equally valid equivalogs, TIGR00344 (cutoff 457) and
    TIGR03683 (cutoff 745). Choosing by length picked the stricter one, which would
    miss divergent symbiont copies for no reason.

    Worse, filtering to the best tier alone drops correct models: `glyS` has
    TIGR00389 (`equivalog`, "glycine--tRNA ligase") and TIGR00211
    (`equivalog_domain`, "glycine--tRNA ligase subunit beta"). Keeping only the
    equivalog scored E. coli GlyS at 52.7 against a cutoff of 243 -- absent -- while
    the domain model it had discarded scores the same protein at 934. So tiers order
    the candidates; they do not exclude them.

    Taking the best hit per gene (04_hmm_screen.collapse) means extra models cost
    only compute, and each still gates confidence with its own trusted cutoff.
    """
    ranked = sorted(
        cands,
        key=lambda r: (TYPE_RANK.get(r.get("family_type", ""), 99),
                       float(r.get("sequence_cutoff") or 1e9)),
    )
    return ranked[:MAX_MODELS_PER_GENE]


def maybe_clean(args) -> None:
    """Drop the bulky library once targets.hmm is built. It is pure scaffolding:
    3.1 GB that nothing downstream reads."""
    if not args.clean:
        return
    import shutil
    freed = 0
    for p in (REFDATA / "hmm_PGAP.HMM.tgz",):
        if p.exists():
            freed += p.stat().st_size
            p.unlink()
    d = REFDATA / "hmm_PGAP"
    if d.is_dir():
        freed += sum(f.stat().st_size for f in d.rglob("*") if f.is_file())
        shutil.rmtree(d)
    if freed:
        log(f"cleaned {freed / 1e9:.1f} GB of HMM library scaffolding")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--clean", action="store_true",
                    help="delete the unpacked HMM library once targets.hmm is built")
    ap.add_argument("--force-library", action="store_true",
                    help="rebuild targets.hmm even if it already covers every model")
    args = ap.parse_args()

    tsv = fetch(PGAP_TSV, REFDATA / "hmm_PGAP.tsv", min_bytes=1_000_000)
    rows = list(csv.DictReader(open(tsv, newline=""), delimiter="\t"))
    log(f"NCBIfam models: {len(rows)}")
    idx = index_by_symbol(rows)

    targets = read_tsv(CONFIG / "target_genes.tsv")
    resolved, unresolved = [], []
    for t in targets:
        gene = t["gene"]
        if gene in NCRNA:
            for acc in NCRNA[gene]:
                resolved.append({
                    "gene": gene, "layer": t["layer"], "role": t["role"],
                    "model": acc, "model_type": "cm", "family_type": "rfam",
                    "cutoff": "", "hmm_length": "", "product": f"{gene} ncRNA",
                })
            continue
        cands = idx.get(gene, [])
        # Gene symbols are not unique across functions. `gatA`/`gatB` are both the
        # transamidosome subunits and the galactitol PTS transporter, and E. coli's
        # PTS proteins scored 298.7 and 202.6 against models with cutoffs 139 and 95
        # -- so the free-living control was carrying a transamidation route it does
        # not have. `lysS` likewise resolves to homocitrate synthase. Where a gene is
        # known to collide, config/target_genes.tsv names the product that counts.
        must = (t.get("product_must_match") or "").strip().lower()
        if must:
            kept = [m for m in cands if must in (m["product_name"] or "").lower()]
            if len(kept) != len(cands):
                log(f"  {gene}: dropped {len(cands) - len(kept)} model(s) whose "
                    f"product is not '{must}'")
            cands = kept
        if not cands:
            unresolved.append(t)
            continue
        for m in top_models(cands):
            resolved.append({
                "gene": gene, "layer": t["layer"], "role": t["role"],
                "model": m["#ncbi_accession"], "model_type": "hmm",
                "family_type": m["family_type"], "cutoff": m["sequence_cutoff"],
                "hmm_length": m["hmm_length"], "product": m["product_name"],
            })

    # Core marker set for the annotation-independent codon anchor.
    for sym in CORE_PREFIXES:
        cands = idx.get(sym, [])
        for m in top_models(cands) if cands else []:
            resolved.append({
                "gene": sym, "layer": "CORE", "role": "core_marker",
                "model": m["#ncbi_accession"], "model_type": "hmm",
                "family_type": m["family_type"], "cutoff": m["sequence_cutoff"],
                "hmm_length": m["hmm_length"], "product": m["product_name"],
            })

    write_tsv(TABLES / "models.tsv", resolved)
    n_core = sum(1 for r in resolved if r["layer"] == "CORE")
    log(f"resolved {len(resolved) - n_core} target models + {n_core} core markers")
    if unresolved:
        log(f"UNRESOLVED (expected: lysU, covered by the lysS model): "
            f"{[t['gene'] for t in unresolved]}")

    # Fetch Rfam covariance models.
    cm_dir = REFDATA / "cm"
    cms = []
    for accs in NCRNA.values():
        for acc in accs:
            p = fetch(RFAM_CM.format(acc=acc), cm_dir / f"{acc}.cm", min_bytes=500)
            cms.append(p)
    combined = REFDATA / "ncrna.cm"
    combined.write_text("".join(p.read_text() for p in cms))
    run(["cmpress", "-F", str(combined)])
    log(f"pressed {len(cms)} covariance models -> {combined.name}")

    # Fetch and subset the HMM library.
    #
    # The library is 424 MB compressed and 2.7 GB / 19k files extracted, but all of
    # that is only scaffolding for building targets.hmm (28 MB). If the pressed
    # subset already covers every wanted model, skip the download and the extraction
    # entirely -- this is the difference between needing 3 GB of scratch and needing
    # 30 MB, and on a shared filesystem 19k small files is its own problem.
    wanted = {r["model"] for r in resolved if r["model_type"] == "hmm"}
    out = REFDATA / "targets.hmm"
    if out.exists() and not args.force_library:
        have = {ln.split()[1] for ln in out.read_text().splitlines()
                if ln.startswith("ACC ")}
        if wanted <= have:
            log(f"targets.hmm already covers all {len(wanted)} models "
                "-- skipping library download")
            run(["hmmpress", "-f", str(out)])
            maybe_clean(args)
            return
        log(f"targets.hmm is missing {len(wanted - have)} model(s) -- rebuilding")

    tgz = fetch(PGAP_LIB, REFDATA / "hmm_PGAP.HMM.tgz", min_bytes=10_000_000)
    # The tarball extracts to hmm_PGAP/, not hmm_PGAP.HMM/ as the archive name
    # suggests. Locate it rather than assuming either.
    if not any((REFDATA / d).is_dir() for d in ("hmm_PGAP", "hmm_PGAP.HMM")):
        log("extracting HMM library ...")
        with tarfile.open(tgz) as tf:
            tf.extractall(REFDATA, filter="data")
    hmm_dir = next(
        (REFDATA / d for d in ("hmm_PGAP", "hmm_PGAP.HMM") if (REFDATA / d).is_dir()),
        REFDATA,
    )

    index = {p.stem: p for p in hmm_dir.rglob("*.HMM")}
    log(f"HMM library: {len(index)} models in {hmm_dir.name}/")

    found, missing = 0, []
    with open(out, "w") as fh:
        for acc in sorted(wanted):
            p = index.get(acc) or next(
                (v for k, v in index.items() if k.split(".")[0] == acc.split(".")[0]),
                None,
            )
            if p is None:
                missing.append(acc)
                continue
            fh.write(p.read_text())
            found += 1
    run(["hmmpress", "-f", str(out)])
    log(f"pressed {found}/{len(wanted)} HMMs -> {out.name}")
    if missing:
        log(f"  models absent from library: {missing[:10]}")
    maybe_clean(args)


if __name__ == "__main__":
    main()
