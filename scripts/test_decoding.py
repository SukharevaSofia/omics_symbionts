"""Sanity tests for the decoding model. Run: python -m pytest scripts/test_decoding.py

These are the tests that catch the failure modes named in PLAN.md section 2.2.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

from decoding import (  # noqa: E402
    anticodon_to_codon,
    charging_gap,
    decode_capacity,
    fourfold_boxes,
    gap_report,
    sense_codons,
    translation_map,
)

ALL_AARS = {
    "alaS", "argS", "asnS", "aspS", "cysS", "glnS", "gltX", "glyQ", "glyS",
    "hisS", "ileS", "leuS", "lysS", "metG", "pheS", "pheT", "proS", "serS",
    "thrS", "trpS", "tyrS", "valS",
}


def test_anticodon_reverse_complement():
    # tRNA-Leu-CAG reads CUG, not GAC.
    assert anticodon_to_codon("CAG") == "CTG"
    assert anticodon_to_codon("UAC") == "GTA"


def test_table_4_keeps_tga_as_sense():
    """Hodgkinia and Mycoplasma use table 4. Assuming table 11 would score TGA as
    stop and invent a gap in exactly the genomes we care about most."""
    assert "TGA" not in sense_codons(11)
    assert "TGA" in sense_codons(4)
    assert translation_map(4)["TGA"] == "W"
    assert len(sense_codons(11)) == 61
    assert len(sense_codons(4)) == 62


def test_unsupported_table_raises_rather_than_defaulting():
    try:
        translation_map(99)
    except ValueError:
        return
    raise AssertionError("silent fallback to table 11 would manufacture gaps")


def test_fourfold_boxes():
    boxes = fourfold_boxes(11)
    assert "CT" in boxes   # Leu
    assert "GT" in boxes   # Val
    assert "TT" not in boxes   # Phe/Leu split
    assert "AT" not in boxes   # Ile/Met split
    assert "TA" not in boxes   # Tyr/stop


def test_strict_rejects_superwobble_permissive_allows_it():
    """A single Val-UAC tRNA: strict reads only GTA/GTG, permissive reads all four."""
    trnas = [("Val", "TAC")]
    strict = decode_capacity(trnas, table=11, permissive=False, enzymes=set())
    perm = decode_capacity(trnas, table=11, permissive=True, enzymes=set())
    assert strict["GTA"] and strict["GTG"]
    assert not strict["GTT"] and not strict["GTC"]
    assert all(perm[c] for c in ("GTT", "GTC", "GTA", "GTG"))


def test_mnmA_does_not_suppress_fourfold_superwobble():
    """MnmA thiolates U34 in tRNA-Lys/Glu/Gln -- all 2-fold NNR boxes. It is not a
    substrate relationship with the 4-fold-box tRNAs, so its presence must not
    remove superwobble at Pro/Thr/Ala/Val.

    An earlier version gated superwobble on mnmA and invented hard gaps at CCC/CCU,
    ACC/ACU, GCC/GCU and GUC/GUU in every genome with a single U34 isoacceptor."""
    trnas = [("Val", "TAC")]
    perm = decode_capacity(trnas, table=11, permissive=True, enzymes={"mnmA"})
    assert perm["GTT"] and perm["GTC"], "mnmA must not suppress 4-fold superwobble"


def test_twofold_box_u34_reads_only_purines():
    """In a 2-fold NNR box, U34 reads A and G only -- superwobble does not apply,
    because the pyrimidine-ending codons encode a different amino acid."""
    trnas = [("Lys", "TTT")]          # reads AAA/AAG; AAT/AAC are Asn
    perm = decode_capacity(trnas, table=11, permissive=True, enzymes=set())
    assert perm["AAA"] and perm["AAG"]
    assert not perm["AAT"] and not perm["AAC"]


def test_inosine_requires_tadA():
    trnas = [("Arg", "ACG")]  # A34
    no_enz = decode_capacity(trnas, table=11, permissive=True, enzymes=set())
    with_enz = decode_capacity(trnas, table=11, permissive=True, enzymes={"tadA"})
    assert not any(no_enz.values())
    assert with_enz["CGT"] and with_enz["CGC"] and with_enz["CGA"]


def test_ile2_requires_tilS():
    """tRNA-Ile-CAU decodes AUA only after lysidine modification."""
    trnas = [("Ile", "CAT")]
    no_enz = decode_capacity(trnas, table=11, permissive=True, enzymes=set())
    with_enz = decode_capacity(trnas, table=11, permissive=True, enzymes={"tilS"})
    assert not no_enz["ATA"]
    assert with_enz["ATA"]


def test_uca_trna_decodes_uga_under_table_4():
    """The decisive case, and one this project got backwards at first.

    Under table 4 UGA is Trp, and the only tRNA that can read it has anticodon
    UCA. Both detectors mislabel that tRNA, because both assign an isotype from
    the anticodon under the standard code: tRNAscan-SE calls it "Sup" (a
    suppressor of a stop that is not a stop here) and ARAGORN calls it "SeC".
    Excluding those labels deleted the tryptophan tRNA of every table-4 genome,
    including Hodgkinia and Nasuia, which encode no other one -- the pipeline
    scored them as unable to translate tryptophan at all. Selenocysteine is not
    the alternative explanation: it needs selA/selB/selD, which no table-4
    genome in the cohort has, and UGA cannot mean Sec under table 4 anyway."""
    for label in ("Sup", "SeC", "Undet"):
        cap = decode_capacity([(label, "TCA")], table=4, permissive=True,
                              enzymes=set())
        assert cap["TGA"], f"{label}/UCA must read UGA as Trp under table 4"
        # U34 reads G as well, so the same tRNA covers UGG -- which is why these
        # genomes need no second Trp tRNA.
        assert cap["TGG"], f"{label}/UCA must also read UGG"
    cap2 = decode_capacity([("Trp", "TCA")], table=4, permissive=True, enzymes=set())
    assert cap2["TGA"] and cap2["TGG"]


def test_uca_trna_stays_excluded_under_table_11():
    """Under table 11 UGA is a stop, so a UCA tRNA decodes no sense codon and a
    genuine tRNA-SeC must not be credited with anything. The table-4 rule must
    not leak into the 256 standard-code genomes in the cohort."""
    cap = decode_capacity([("SeC", "TCA")], table=11, permissive=True, enzymes=set())
    assert "TGA" not in cap, "TGA is not a sense codon under table 11"
    assert not any(cap.values()), "a UCA tRNA decodes nothing under table 11"


def test_pyrrolysine_trna_is_never_reinterpreted():
    """tRNA-Pyl reads UAG with anticodon CUA, which is not UCA. It must stay
    excluded under every table -- the table-4 rule keys on the anticodon, not on
    the isotype label being unusual."""
    for table in (4, 11):
        cap = decode_capacity([("Pyl", "CTA")], table=table, permissive=True,
                              enzymes=set())
        assert not any(cap.values())


def test_hodgkinia_trp_is_covered_by_its_only_uca_trna():
    """Regression test for the real genome. Hodgkinia's tRNA set, as the
    detectors report it: no Trp isotype anywhere, one Sup/UCA call. Both Trp
    codons must come out readable, and the Trp gap must be zero."""
    hodgkinia = [("Ala", "TGC"), ("Asp", "GTC"), ("Cys", "GCA"), ("Gln", "TTG"),
                 ("Glu", "TTC"), ("Gly", "GCC"), ("Gly", "TCC"), ("His", "GTG"),
                 ("Ile", "GAT"), ("Ile2", "CAT"), ("Lys", "TTT"), ("Met", "CAT"),
                 ("Phe", "GAA"), ("Pro", "TGG"), ("Sup", "TCA"), ("Thr", "GGT"),
                 ("Thr", "TGT"), ("Val", "TAC"), ("fMet", "CAT")]
    rep = gap_report({"TGA": 500, "TGG": 300, "GCT": 100},
                     hodgkinia, table=4, enzymes={"tadA", "tilS"})
    assert rep["hard_gap"] == 0.0, rep["undecodable"]


def test_ile2_label_variants_both_accepted():
    """tRNAscan-SE 2.0 emits "Ile2"; ARAGORN and older output emit "Ile". Missing
    either label costs a spurious AUA gap in every genome, controls included --
    this is exactly what the first E. coli smoke run showed."""
    for label in ("Ile", "Ile2"):
        cap = decode_capacity(
            [(label, "CAT")], table=11, permissive=True, enzymes={"tilS"}
        )
        assert cap["ATA"], f"{label} with tilS must decode AUA"


def test_wobble_does_not_cross_amino_acid_boundaries():
    """G34 reads C and U at position 3. A Met tRNA must not pick up an Ile codon."""
    cap = decode_capacity([("Met", "CAT")], table=11, permissive=True, enzymes=set())
    assert cap["ATG"]
    assert not cap["ATA"] and not cap["ATT"] and not cap["ATC"]


def test_minimal_sufficient_set_has_no_hard_gap():
    """Hypothesis H2: a reduction that stops at the edge of decodability should show
    zero hard gap. One U34 tRNA per four-fold box plus split-box coverage.

    Note the two boxes that a naive one-tRNA-per-box set gets wrong, and which real
    minimal genomes must solve explicitly: AUA (Ile, needs its own U34 tRNA or
    lysidine) and the Arg CGN box (needs U34, not the C34 that reads CGG alone)."""
    trnas = [
        ("Phe", "GAA"), ("Leu", "TAA"), ("Leu", "TAG"), ("Ile", "GAT"),
        ("Ile", "TAT"), ("Met", "CAT"), ("Val", "TAC"), ("Ser", "TGA"),
        ("Ser", "GCT"), ("Pro", "TGG"), ("Thr", "TGT"), ("Ala", "TGC"),
        ("Tyr", "GTA"), ("His", "GTG"), ("Gln", "TTG"), ("Asn", "GTT"),
        ("Lys", "TTT"), ("Asp", "GTC"), ("Glu", "TTC"), ("Cys", "GCA"),
        ("Trp", "CCA"), ("Arg", "TCT"), ("Arg", "TCG"), ("Gly", "TCC"),
    ]
    counts = {c: 10 for c in sense_codons(11)}
    rep = gap_report(counts, trnas, table=11, enzymes=set())
    assert rep["permissive"]["codons_undecodable"] == 0, rep["permissive"][
        "undecodable_codons"
    ]
    # ...but strict rules alone cannot read the four-fold boxes' U/C codons.
    assert rep["strict"]["codons_undecodable"] > 0
    assert rep["hard_gap"] == 0


def test_unused_codons_are_not_gaps():
    """A codon with zero usage is absence of demand, not a gap."""
    trnas = [("Val", "TAC")]
    counts = {"GTA": 100, "GTG": 50}
    rep = gap_report(counts, trnas, table=11, enzymes=set())
    assert rep["permissive"]["codons_used"] == 2
    assert rep["hard_gap"] == 0


def test_gap_is_usage_weighted():
    trnas = [("Val", "TAC")]
    counts = {"GTA": 999, "TTT": 1}   # Phe codon undecodable
    rep = gap_report(counts, trnas, table=11, enzymes=set())
    assert 0 < rep["permissive"]["weighted_gap"] < 0.01
    assert rep["permissive"]["unweighted_gap"] == 0.5


def test_gatcab_rescues_missing_glnS():
    """The check that stops the pipeline flagging normal bacteria."""
    without = ALL_AARS - {"glnS"}
    assert "Gln" in charging_gap(without)["aa_uncharged"]
    assert "Gln" not in charging_gap(without | {"gatA", "gatB", "gatC"})["aa_uncharged"]


def test_gatcab_rescues_missing_asnS():
    without = ALL_AARS - {"asnS"}
    assert "Asn" in charging_gap(without)["aa_uncharged"]
    assert "Asn" not in charging_gap(without | {"gatA", "gatB", "gatC"})["aa_uncharged"]


def test_complete_aars_set_has_no_charging_gap():
    assert charging_gap(ALL_AARS)["n_aa_uncharged"] == 0


def test_fused_glyQS_counts():
    partial = (ALL_AARS - {"glyQ", "glyS"}) | {"glyQS"}
    assert "Gly" not in charging_gap(partial)["aa_uncharged"]


if __name__ == "__main__":
    failures = 0
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            try:
                fn()
                print(f"PASS  {name}")
            except Exception as exc:  # noqa: BLE001
                failures += 1
                print(f"FAIL  {name}: {exc}")
    print(f"\n{failures} failure(s)")
    sys.exit(1 if failures else 0)
