"""Codon decoding model: which codons can a given tRNA set actually read?

The whole project rests on this module, so it is kept standalone and testable.

Two stringencies are evaluated and the difference between them is the uncertainty
estimate:

  STRICT      Watson-Crick plus G:U wobble only. No superwobble, no inosine.
  PERMISSIVE  adds I34 (needs tadA), lysidine-dependent AUA (needs tilS), and
              superwobble by unmodified U34 in four-fold degenerate boxes.

A codon undecodable under PERMISSIVE is a *hard gap* and is what the project claims.
A codon decodable only under PERMISSIVE is a *soft gap*: reported, never claimed.

Genetic code is never assumed -- the caller passes the NCBI translation table taken
from the annotation's /transl_table qualifier. Table 4 (UGA = Trp) matters: Hodgkinia
cicadicola and the Mycoplasmas use it, and assuming table 11 would invent a gap in
exactly the most interesting genomes.
"""

from __future__ import annotations

from collections import defaultdict

BASES = "TCAG"
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}

# NCBI translation tables, as 64-character strings in TCAG x TCAG x TCAG order.
TRANSL_TABLES = {
    11: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    4: "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    25: "FFLLSSSSYY**CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
}

ALL_CODONS = [a + b + c for a in BASES for b in BASES for c in BASES]

# Isotypes that are never general decoders, whatever their anticodon says.
SPECIAL_ISOTYPES = {"SeC", "Sec", "SelCys", "Undet", "Sup", "Pyl"}


def translation_map(table: int) -> dict[str, str]:
    if table not in TRANSL_TABLES:
        raise ValueError(
            f"translation table {table} not supported; add it to TRANSL_TABLES "
            "rather than falling back to 11 -- a silent fallback is how this "
            "pipeline would invent gaps"
        )
    return dict(zip(ALL_CODONS, TRANSL_TABLES[table]))


def sense_codons(table: int) -> list[str]:
    aa = translation_map(table)
    return [c for c in ALL_CODONS if aa[c] != "*"]


def anticodon_to_codon(anticodon: str) -> str:
    """tRNA anticodons are written 5'->3'; position 34 is its first base and pairs
    with codon position 3. So the cognate codon is the reverse complement."""
    ac = anticodon.upper().replace("U", "T")
    return "".join(COMPLEMENT[b] for b in reversed(ac))


def fourfold_boxes(table: int) -> set[str]:
    """Codon boxes (first two bases) where all four third positions encode the same
    amino acid. Superwobble by unmodified U34 is only credible inside these."""
    aa = translation_map(table)
    boxes = set()
    for a in BASES:
        for b in BASES:
            encoded = {aa[a + b + c] for c in BASES}
            if len(encoded) == 1 and "*" not in encoded:
                boxes.add(a + b)
    return boxes


def readable_third_positions(
    n34: str,
    box: str,
    *,
    permissive: bool,
    fourfold: set[str],
    has_tadA: bool,
    has_mnmA: bool,
) -> set[str]:
    """Third codon positions a tRNA with this wobble base can read."""
    n34 = n34.upper().replace("U", "T")

    if n34 == "G":
        return {"C", "T"}

    if n34 == "C":
        return {"G"}

    if n34 == "A":
        # A34 is essentially always deaminated to inosine. Without tadA there is no
        # route to I34, so an A34 tRNA decodes nothing we are willing to count.
        if permissive and has_tadA:
            return {"T", "C", "A"}
        return set()

    if n34 == "T":  # U34
        reads = {"A", "G"}
        if permissive and box in fourfold:
            # Superwobble: an unmodified or cmo5U-modified U34 in a four-fold box
            # reads all four third positions. This is how minimal genomes get away
            # with one tRNA per box.
            #
            # MnmA does NOT suppress this. Its substrates are tRNA-Lys(UUU),
            # tRNA-Glu(UUC) and tRNA-Gln(UUG) -- all 2-fold NNR boxes, where U34
            # reads A/G with or without thiolation. Gating four-fold superwobble on
            # mnmA (as an earlier version did) invented hard gaps at CCC/CCU,
            # ACC/ACU, GCC/GCU and GUC/GUU in every genome carrying a single U34
            # isoacceptor -- which is most reduced genomes, and precisely the codons
            # the project reports on.
            reads |= {"T", "C"}
        return reads

    return set()


def decode_capacity(
    trnas: list[tuple[str, str]],
    *,
    table: int,
    permissive: bool,
    enzymes: set[str],
) -> dict[str, set[str]]:
    """Map each sense codon to the set of tRNA isotypes that can read it.

    `trnas` is a list of (isotype, anticodon) pairs, e.g. [("Leu", "CAG"), ...].
    `enzymes` is the set of modification gene symbols called present in this genome.
    """
    has_tadA = "tadA" in enzymes
    has_tilS = "tilS" in enzymes
    has_mnmA = "mnmA" in enzymes
    fourfold = fourfold_boxes(table)
    aa = translation_map(table)

    capacity: dict[str, set[str]] = {c: set() for c in sense_codons(table)}

    # Under a table where UGA is a sense codon -- table 4 -- the tRNA that reads it
    # is tRNA-Trp(UCA), and it is the ONLY route to UGA. Both detectors mislabel it,
    # for the same reason: they assign an isotype from the anticodon under the
    # standard code, where UCA reads a stop. tRNAscan-SE therefore reports it as
    # "Sup" (a suppressor of a stop it does not know has been reassigned) and
    # ARAGORN as "SeC".
    #
    # An earlier version of this function excluded every such call, reasoning that
    # tRNA-SeC needs a SECIS element and so decodes nothing. That is right about
    # selenocysteine and wrong here, and it inverted the intended effect: instead of
    # protecting a real Trp gap it manufactured one, in every table-4 genome -- 85
    # of 94 in this cohort, Hodgkinia and Nasuia among them, which have no other Trp
    # tRNA at all and were scored as unable to translate tryptophan.
    #
    # The distinction is decidable. A genuine tRNA-Sec requires selA, selB and selD;
    # no table-4 genome in this cohort encodes any of the three (checked separately,
    # 0 of 94), and in a table-4 genome UGA cannot mean selenocysteine anyway. Under
    # table 11 UGA is a stop, nothing sense-coding is at stake, and the exclusion
    # below still applies.
    uga_is_sense = aa.get("TGA") == "W"

    for isotype, anticodon in trnas:
        if isotype in SPECIAL_ISOTYPES:
            if uga_is_sense and anticodon.upper().replace("U", "T") == "TCA":
                isotype = "Trp"
            else:
                continue

        cognate = anticodon_to_codon(anticodon)
        box = cognate[:2]
        n34 = anticodon.upper().replace("U", "T")[0]

        # tRNA-Ile2 (anticodon CAU) decodes AUA only after lysidine modification by
        # TilS. Untreated it reads AUG and would compete with initiator tRNA-Met.
        # tRNAscan-SE 2.0 labels this isotype "Ile2"; older output and ARAGORN call
        # it "Ile". Accept both -- missing this label costs a spurious AUA gap in
        # every genome, including the free-living controls.
        if isotype in ("Ile", "Ile2") and anticodon.upper().replace("U", "T") == "CAT":
            if permissive and has_tilS:
                capacity.setdefault("ATA", set()).add(isotype)
            continue

        for third in readable_third_positions(
            n34,
            box,
            permissive=permissive,
            fourfold=fourfold,
            has_tadA=has_tadA,
            has_mnmA=has_mnmA,
        ):
            codon = box + third
            if codon in capacity and aa[codon] == _isotype_aa(isotype, aa[codon]):
                capacity[codon].add(isotype)

    return capacity


def _isotype_aa(isotype: str, observed_aa: str) -> str:
    """Guard against a tRNA decoding a codon for the wrong amino acid, which wobble
    expansion can otherwise produce at box boundaries (e.g. the ATA/ATG split, or
    stop codons inside a box). Returns observed_aa when the isotype is consistent."""
    three_to_one = {
        "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
        "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
        "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
        "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
        # Detector-specific isotype labels.
        "Ile2": "I", "fMet": "M", "iMet": "M", "Met_f": "M",
    }
    expected = three_to_one.get(isotype)
    if expected is None:          # fMet, Ile2, Undet, Sup -- handled by callers
        return observed_aa
    return observed_aa if expected == observed_aa else "\0"


def gap_report(
    codon_counts: dict[str, int],
    trnas: list[tuple[str, str]],
    *,
    table: int,
    enzymes: set[str],
) -> dict:
    """Decoding gap under both stringencies.

    Returns counts and usage-weighted fractions. Only codons *in use* are counted:
    a codon the genome never uses is not a gap, it is an absence of demand.
    """
    out = {}
    for name, permissive in (("strict", False), ("permissive", True)):
        capacity = decode_capacity(
            trnas, table=table, permissive=permissive, enzymes=enzymes
        )
        used = {c: n for c, n in codon_counts.items() if n > 0 and c in capacity}
        undecodable = {c: n for c, n in used.items() if not capacity[c]}
        total = sum(used.values()) or 1
        out[name] = {
            "codons_used": len(used),
            "codons_undecodable": len(undecodable),
            "undecodable_codons": sorted(undecodable),
            "weighted_gap": sum(undecodable.values()) / total,
            "unweighted_gap": len(undecodable) / (len(used) or 1),
        }
    out["hard_gap"] = out["permissive"]["weighted_gap"]
    out["soft_gap"] = out["strict"]["weighted_gap"] - out["permissive"]["weighted_gap"]
    return out


def charging_gap(enzymes: set[str]) -> dict:
    """Amino acids with no route to a charged tRNA.

    Scores *routes*, not enzyme presence. Missing GlnRS or AsnRS is normal in
    bacteria that use the GatCAB transamidation route, and counting it as a gap
    would flag a large fraction of perfectly healthy genomes.
    """
    direct = {
        "Ala": {"alaS"}, "Arg": {"argS"}, "Asn": {"asnS"}, "Asp": {"aspS"},
        "Cys": {"cysS"}, "Gln": {"glnS"}, "Glu": {"gltX"}, "His": {"hisS"},
        "Ile": {"ileS"}, "Leu": {"leuS"}, "Lys": {"lysS", "lysU"}, "Met": {"metG"},
        "Pro": {"proS"}, "Ser": {"serS"}, "Thr": {"thrS"}, "Trp": {"trpS"},
        "Tyr": {"tyrS"}, "Val": {"valS"},
    }
    missing = {aa for aa, genes in direct.items() if not (genes & enzymes)}

    # Gly needs either both subunits or the fused form.
    if not ({"glyQ", "glyS"} <= enzymes or "glyQS" in enzymes):
        missing.add("Gly")
    # Phe needs both subunits.
    if not {"pheS", "pheT"} <= enzymes:
        missing.add("Phe")

    # Indirect rescue: GatCAB + GluRS covers Gln; GatCAB + AspRS covers Asn.
    gatcab = {"gatA", "gatB", "gatC"} <= enzymes
    if gatcab:
        if "gltX" in enzymes:
            missing.discard("Gln")
        if "aspS" in enzymes:
            missing.discard("Asn")

    return {
        "aa_uncharged": sorted(missing),
        "n_aa_uncharged": len(missing),
        "charging_gap": len(missing) / 20,
        "indirect_route_used": gatcab,
    }
