"""Step 07 -- the four-layer translation-gap score.

Combines tRNA calls (03), gene calls (04) and codon counts (05) through the decoding
model in scripts/decoding.py.

Output per genome, deliberately a vector rather than one number -- a composite alone
hides which layer failed, and the mechanism is half the result:

  L1_hard   fraction of codon usage with no decoder even under PERMISSIVE rules
  L1_soft   extra fraction undecodable under STRICT rules only (the uncertainty band)
  L2        fraction of amino acids with no charging route (indirect routes counted)
  L3        fraction of decoding-relevant modification enzymes absent
  L4        fraction of tRNA maturation activities absent

Each is computed twice over the tRNA confidence tiers (confident-only vs
confident+candidate). Where those two disagree, the genome's score is driven by
detection sensitivity rather than biology, and `trna_sensitive` flags it.

Usage:
    python -I scripts/07_gap_score.py
"""
from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from common import (  # noqa: E402
    TABLES, assembly_quality, genome_table, log, read_tsv, write_tsv,
)
from decoding import charging_gap, gap_report  # noqa: E402

# Modification enzymes whose product is required for a decoding event, as opposed to
# stability or fidelity. Only these enter L3; the rest are covariates.
L3_DECODING = {
    "tadA", "tilS", "mnmA", "mnmE", "mnmG", "mnmC", "trmD", "tsaB", "tsaC",
    "tsaD", "tsaE", "miaA", "miaB", "tgt", "queA", "queC", "queD", "queE",
    "queF", "queG", "cmoA", "cmoB", "trmL", "truA",
}
L4_GENES = {"rnpA", "rnpB", "rnz", "rnd", "cca", "pth", "ssrA", "smpB",
            "arfA", "arfB"}

# Melnikov et al. 2018 scored editing domains in these six. Used as covariate only --
# that axis is already published genome-wide (PLAN.md 1.1).
EDITING_AARS = {"leuS", "ileS", "valS", "thrS", "alaS", "pheT"}


# The only two enzymes whose absence changes what decoding.decode_capacity()
# computes: tadA gates I34 (and with it the whole CGN box), tilS gates AUA.
#
# Defined by what the model consults, not by what is biologically plausible.
# mnmA is passed to the decoding model but deliberately inert there -- its
# substrates are 2-fold boxes where U34 reads A/G regardless -- and cmoA/cmoB are
# not consulted at all, because superwobble in a 4-fold box is granted whether or
# not U34 carries cmo5U. Listing them here would claim a mechanistic link the code
# does not implement.
#
# This separation is load-bearing for the write-up. L3 as a whole is an
# anticodon-region modification-loss index: most of a reduced genome's L3 comes
# from queuosine (7 genes), t6A37 (4) and friends, which change accuracy and
# efficiency but block no codon -- an unmodified G34 still reads C and U. Reporting
# L3 as "modification loss that breaks decoding" would overstate the computation.
L3_GATING = {"tadA", "tilS"}

# Core ribosomal proteins a record must carry to count as a genome rather than a
# plasmid. Same constant as the outlier gate in 08_stats.
MIN_CORE_PROTEINS = 25


def fraction_absent(present: set[str], universe: set[str]) -> float:
    return len(universe - present) / len(universe) if universe else 0.0


def validated_genes(rows: list[dict], controls: set[str]) -> tuple[set[str], set[str]]:
    """Keep only genes whose model actually finds them in a free-living control.

    A model that cannot detect its own gene in E. coli has no standing to declare it
    absent in a symbiont, but it will do so in every genome at once -- producing a
    constant offset that looks like a real, universal loss. In the pilot this hit
    `cca`: NCBIfam ships exactly one CCA-nucleotidyltransferase model and E. coli's
    enzyme does not match it at any threshold, so every genome scored cca-absent and
    tier D carried a spurious L4 gap of 0.40.

    So the controls decide which models are usable. Genes that fail are dropped from
    the denominator and reported, rather than silently inflating every score.
    """
    seen_in_control: set[str] = set()
    all_genes: set[str] = set()
    for r in rows:
        all_genes.add(r["gene"])
        if r["accession"] in controls and r["call"] == "confident":
            seen_in_control.add(r["gene"])
    return seen_in_control, all_genes - seen_in_control


def main() -> None:
    genomes = {g["accession"]: g for g in genome_table()}
    stats = {r["accession"]: r for r in read_tsv(TABLES / "annotation_stats.tsv")}
    codons = {r["accession"]: r for r in read_tsv(TABLES / "codon_counts.tsv")}

    trna_by_acc: dict[str, list[dict]] = defaultdict(list)
    for r in read_tsv(TABLES / "trna_calls.tsv"):
        trna_by_acc[r["accession"]].append(r)

    resolved = TABLES / "gene_calls_resolved.tsv"
    if not resolved.exists():
        sys.exit(
            "gene_calls_resolved.tsv missing -- run 06_rescue.py first.\n"
            "Scoring raw HMM cutoff calls would inflate L2/L3/L4 toward 1.00: "
            "tier-A genomes have essentially no synthetase above a trusted cutoff."
        )
    gene_rows = read_tsv(resolved)
    calls_by_acc: dict[str, dict[str, str]] = defaultdict(dict)
    for r in gene_rows:
        calls_by_acc[r["accession"]][r["gene"]] = r["call"]

    # Gate the model set on the free-living controls before scoring anything.
    controls = {a for a, g in genomes.items() if g["tier"] == "D"}
    if controls:
        usable, unusable = validated_genes(gene_rows, controls)
        l3_universe = L3_DECODING & usable
        l4_universe = L4_GENES & usable
        dropped = (L3_DECODING | L4_GENES) - usable
        if dropped:
            log(f"models dropped (not detectable in any tier-D control): "
                f"{sorted(dropped)}")
    else:
        log("=" * 70)
        log("WARNING: no tier-D controls in this run.")
        log("  Model validation is SKIPPED, so layer denominators include models")
        log("  that may detect nothing, and the rescue query bank has no")
        log("  free-living genome to draw reference sequences from.")
        log("  L2/L3/L4 will be inflated, typically to 1.00. Do not interpret them.")
        log("=" * 70)
        l3_universe, l4_universe = L3_DECODING, L4_GENES

    rows = []
    for acc, g in genomes.items():
        if acc not in codons or acc not in stats:
            continue
        table = int(codons[acc]["transl_table"])
        whole = {k: int(v) for k, v in json.loads(codons[acc]["whole_counts"]).items()}
        core = {k: int(v) for k, v in json.loads(codons[acc]["core_counts"]).items()}

        calls = calls_by_acc[acc]
        present = {gene for gene, c in calls.items() if c == "confident"}

        rec = {
            # Travels with the data so the caveat cannot be lost from a log.
            "model_validation": "ok" if controls else "SKIPPED_NO_CONTROLS",
            "accession": acc, "tier": g["tier"], "organism": g["organism"],
            "species": g["species"], "transl_table": table,
            "genome_bp": stats[acc]["genome_bp"], "n_cds": stats[acc]["n_cds"],
            "coding_density": stats[acc]["coding_density"],
            "n_core_proteins": codons[acc]["n_core_proteins"],
        }

        for tier_name, keep in (("conf", {"confident"}),
                                ("all", {"confident", "candidate"})):
            trnas = [
                (t["isotype"], t["anticodon"])
                for t in trna_by_acc[acc] if t["confidence"] in keep
            ]
            rec[f"n_trna_{tier_name}"] = len(trnas)
            for cset_name, counts in (("whole", whole), ("core", core)):
                if not counts:
                    continue
                rep = gap_report(counts, trnas, table=table, enzymes=present)
                rec[f"L1_hard_{cset_name}_{tier_name}"] = round(rep["hard_gap"], 5)
                rec[f"L1_soft_{cset_name}_{tier_name}"] = round(rep["soft_gap"], 5)
                rec[f"L1_ncodon_{cset_name}_{tier_name}"] = \
                    rep["permissive"]["codons_undecodable"]
                if cset_name == "core" and tier_name == "all":
                    rec["undecodable_codons"] = ";".join(
                        rep["permissive"]["undecodable_codons"])

        chg = charging_gap(present)
        rec["L2"] = round(chg["charging_gap"], 4)
        rec["L2_missing"] = ";".join(chg["aa_uncharged"])
        rec["gatCAB"] = int(chg["indirect_route_used"])

        rec["L3"] = round(fraction_absent(present, l3_universe), 4)
        rec["L3_missing"] = ";".join(sorted(l3_universe - present))
        gating = L3_GATING & l3_universe
        rec["L3_decode_gating"] = round(fraction_absent(present, gating), 4)
        rec["L3_decode_gating_missing"] = ";".join(sorted(gating - present))
        rec["L4"] = round(fraction_absent(present, l4_universe), 4)
        rec["L4_missing"] = ";".join(sorted(l4_universe - present))
        rec["editing_aars_present"] = len(EDITING_AARS & present)

        # A decoding gap is only meaningful for something that encodes a ribosome.
        # NCBI labels plasmid-only assembly records "Complete Genome", and at the
        # tier-A size cut those records -- Klebsiella oxytoca 290 kb, Salmonella
        # 297 kb, Pseudomonas aeruginosa 72 kb -- enter the study set looking like
        # extreme reduction. They carry no core ribosomal proteins and no tRNAs, so
        # they score L1 = L2 = 1.00 by construction and rank above every real
        # symbiont. The flag travels with the data; 08_stats gates on it.
        # Whether this genome's absences are interpretable at all. Kept beside the
        # score, never folded into it: the gap is what it is, and this says how
        # much of it the assembly could have invented.
        rec.update(assembly_quality(acc))

        rec["ribosome_intact"] = int(
            int(codons[acc]["n_core_proteins"]) >= MIN_CORE_PROTEINS
        )

        # Flag genomes whose answer depends on tRNA detection sensitivity.
        hc = rec.get("L1_hard_whole_conf")
        ha = rec.get("L1_hard_whole_all")
        rec["trna_sensitive"] = int(
            hc is not None and ha is not None and abs(hc - ha) > 0.01
        )
        # Composite for ranking only. The vector above is the actual result.
        rec["composite"] = round(
            0.4 * (ha if ha is not None else 0) + 0.3 * rec["L2"]
            + 0.2 * rec["L3"] + 0.1 * rec["L4"], 4
        )
        rows.append(rec)

    rows.sort(key=lambda r: -r["composite"])
    write_tsv(TABLES / "gap_scores.tsv", rows)

    for t in ("D", "C", "B", "A"):
        sub = [r for r in rows if r["tier"] == t]
        if not sub:
            continue
        mean_hard = sum(r.get("L1_hard_whole_all", 0) for r in sub) / len(sub)
        mean_l2 = sum(r["L2"] for r in sub) / len(sub)
        log(f"tier {t}: n={len(sub):4d}  mean L1_hard={mean_hard:.4f}  "
            f"mean L2={mean_l2:.4f}")

    sens = sum(r["trna_sensitive"] for r in rows)
    if sens:
        log(f"{sens} genomes are sensitive to tRNA detection tier")


if __name__ == "__main__":
    main()
